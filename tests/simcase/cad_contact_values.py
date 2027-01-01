# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Writes cad_contact_cases.json, the CAD contact corpus (contract version 17 section 11, draft of
claude/cad17-contact-contract bf847f0e00), from cad_contact_oracle.py.

    python tests/simcase/cad_contact_values.py           # rewrite the corpus
    python tests/simcase/cad_contact_values.py --check   # exit 1 if the file differs from what this writes

Every number in the corpus comes from here; test_cad_contact_corpus.py recomputes them. The fixtures are the stage 6b
and stage 4 documents (cad_structure_cases.json, cad_analysis_cases.json) with other dimensions; each was replayed by
the CAD worker before registration and its contact reported (section 11.2). Registered before the solve: nothing here
runs a solver of the product."""
import copy
import json
import sys
from pathlib import Path

import cad_contact_oracle as O

HERE = Path(__file__).parent
OUT = HERE / "cad_contact_cases.json"
STRUCTURE = json.loads((HERE / "cad_structure_cases.json").read_text(encoding="utf-8"))["fixtures"]
ANALYSIS = json.loads((HERE / "cad_analysis_cases.json").read_text(encoding="utf-8"))["fixtures"]

def _rect_points(pre, x0, y0, w, h):
    s = min(1.0, w / 10, h / 10)
    return {pre + "a": [x0 + 0.4 * s, y0 - 0.2 * s], pre + "b": [x0 + w + 0.7 * s, y0 + 0.9 * s],
            pre + "c": [x0 + w - 0.6 * s, y0 + h + 0.3 * s], pre + "d": [x0 - 0.5 * s, y0 + h - 0.8 * s]}


def stacked(lower, upper, x0=0.0, y0=0.0):
    """body3 (``lower`` = (width x, height y, depth z)) with body7 (``upper``) on its top face, its corner at (x0, y0)."""
    doc = copy.deepcopy(STRUCTURE["stacked_bond"])
    for c in doc["commands"]:
        if c["op"] == "sketch":
            pre = "r-" if c["id"] == "sketch5" else ""
            w, h = (upper if pre else lower)[:2]
            new = {pre + "width": w, pre + "height": h, "r-x0": x0, "r-y0": y0}
            for k in c["constraints"]:
                if k["id"] in new:
                    k["value"] = new[k["id"]]
            pts = _rect_points(pre, x0 if pre else 0.0, y0 if pre else 0.0, w, h)
            for p in c["points"]:
                p["xy"] = pts[p["id"]]
        if c["op"] == "extrude":
            c["depth"] = (lower if c["body"] == "body3" else upper)[2]
    return doc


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


def tee_on_plate(plate, stem, cap, boss, boss_centre_x):
    """A plate (body3) with a T on it (body7): a stem standing on the plate, a wider cap on the stem and a small boss on
    the cap, its centre at (``boss_centre_x``, the plate's middle in y). Sizes (w along x, h along y, d along z) in mm;
    the stem and the cap are centred on the plate. The stem's and the cap's sides in y are coplanar, so the kernel
    merges them into faces without a sketch name; no condition is put on those."""
    sx, sy = (plate[0] - stem[0]) / 2, (plate[1] - stem[1]) / 2
    doc = stacked(plate, stem, x0=sx, y0=sy)
    cx, cy = (plate[0] - cap[0]) / 2, (plate[1] - cap[1]) / 2
    doc["workplanes"] += [{"id": "wp8", "on_face": "body7/extrude6/sketch5/end", "offset": 0},
                          {"id": "wp11", "on_face": "body7/extrude10/sketch9/end", "offset": 0}]
    doc["commands"] += [
        _rect_sketch("sketch9", "wp8", "c-", cx, cy, cap[0], cap[1]),
        {"op": "extrude", "id": "extrude10", "sketch": "sketch9", "body": "body7", "operation": "join", "depth": cap[2],
         "flip": False},
        _rect_sketch("sketch12", "wp11", "s-", boss_centre_x - boss[0] / 2, plate[1] / 2 - boss[1] / 2, boss[0],
                     boss[1]),
        {"op": "extrude", "id": "extrude13", "sketch": "sketch12", "body": "body7", "operation": "join", "depth": boss[2],
         "flip": False}]
    doc["next_id"] = 14
    return doc


def box(width, height, depth):
    """The stage 6b one-body document (beam) with its sketch dimensions and extrude depth set (mm)."""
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


def core_in_tube(core_radius, outer_radius, length, angle=90):
    """A solid cylinder (body3, radius a) in a tube (body6, a to b), both revolved about y by ``angle`` from the
    concentric document of cad_analysis_cases.json; the axis along y, ``length`` long."""
    doc = copy.deepcopy(ANALYSIS["concentric"])
    for c in doc["commands"]:
        if c["op"] == "sketch":
            pre = "e-" if c["id"] == "sketch4" else ""
            x0, w = (core_radius, outer_radius - core_radius) if pre else (0.0, core_radius)
            new = {pre + "x0": x0, pre + "y0": 0.0, pre + ("width" if pre else "thickness"): w, pre + "height": length}
            for k in c["constraints"]:
                if k["id"] in new:
                    k["value"] = new[k["id"]]
            s = 1.0
            pts = {pre + "a": [x0 + 0.4 * s, -0.2 * s], pre + "b": [x0 + w + 0.7 * s, 0.9 * s],
                   pre + "c": [x0 + w - 0.6 * s, length + 0.3 * s], pre + "d": [x0 - 0.5 * s if pre else x0 + 0.5, length - 0.8 * s]}
            for p in c["points"]:
                p["xy"] = pts[p["id"]]
        if c["op"] == "revolve":
            c["angle"] = angle
    return doc


MATERIALS = {
    "steel": {"young_modulus": 200e9, "poisson_ratio": 0.3, "density": 7850.0},
    "steel_nu0": {"young_modulus": 200e9, "poisson_ratio": 0.0, "density": 7850.0},
    "aluminium_nu0": {"young_modulus": 70e9, "poisson_ratio": 0.0, "density": 2700.0},
    "aluminium": {"young_modulus": 70e9, "poisson_ratio": 0.33, "density": 2700.0},
}
# CT4 and CT5: the gates and the measurements behind them, made with the independent contact code before any code
# of the solve (studies/cad_contact_gate_measurements.py, 2027-01-01). Each gate is about three times what that code
# itself misses on the CAD worker's own mesh of the fixture at the case's size, for the engine's own contact method,
# and stays far from what the case tells apart (four times, sliding against bonded).
MEASURED = {
    "CT4": {
        "tip_tol": 0.02, "slip_tol": 0.02, "bonded_tol": 0.01, "ratio_tol": 0.02,
        "text": (
            "Two steel cantilevers 100 x 10 x 5 mm (E 200 GPa, nu 0.3), body7 on body3, in contact over their 1000 mm2; "
            "both clamped at x = 0 (side/left), 10 N down spread over body7's tip face; order 2 at h 2.5 mm. Beam "
            "theory for two beams that slide without friction: both take the same curvature, so each carries half the "
            "moment and the contact passes F / 2 at the tip; the tip deflection is F L^3 / (6 E I) = 0.0800 mm "
            "(I = 10 x 5^3 / 12 mm4 of one beam) and the faces slide at the free end by t times the slope there, "
            "F L^2 t / (4 E I) = 6.00 um (the master's u_x minus the slave's, negative). Bonded (no interface entry), "
            "the pair has 8 I and a quarter of the deflection, 0.0200 mm. Measured beforehand with the independent "
            "code: on the worker's own mesh of this fixture at h 2.5 mm the 3D tip is 0.58 % and the slip 0.49 % "
            "below beam theory, and on structured meshes refined to 80 x 4 x 2 and 40 x 8 x 4 elements per beam the "
            "difference settles near 0.5 % and 0.4 %: that is three-dimensional (the load reaches the lower beam as a "
            "strip near the tip, and the section is only twice as wide as deep), not discretization. Bonded, the 3D "
            "tip is 0.01 % from F L^3 / (24 E I), and the ratio of the two is 3.974. Gates: the tip and the slip "
            "within 2 %, the bonded tip within 1 %, the ratio within 2 % of 4."),
    },
    "CT5": {
        "q_tol_o1": 0.03, "u_tol_o1": 0.01, "q_tol_o2": 0.01, "u_tol_o2": 0.005,
        "text": (
            "A quarter of a solid aluminium cylinder (radius 10 mm; E 70 GPa, nu 0.33; body3) in a steel tube "
            "(10 to 20 mm; E 200 GPa, nu 0.3; body6), 10 mm long along y, both revolved by 90 degrees, their "
            "touching cylindrical faces in contact (the core the slave); the two cut planes and both ends held by "
            "symmetry (the ends make it plane strain), 10 MPa on the tube's outside; order 1 and order 2 at "
            "h 2.5 mm. Lame's compound cylinder in plane strain, the contact pressure q the unknown that makes the "
            "radial displacements equal at r = a: q = 7.5865 MPa (less than the 10 MPa outside: the core is "
            "softer), u_r(b) = -0.66642 um. Plane strain by the symmetry ends makes Lame exact for this part: there "
            "is no thin-wall or beam assumption to leave out, and what a solve misses is its discretization and the "
            "faceting of the curved contact (the chord normal of section 11.5). Measured beforehand with the "
            "independent code on the worker's own meshes of this fixture: force over paired area -1.02 % (order 1) "
            "and -0.19 % (order 2) at h 2.5 mm, -0.28 % and -0.05 % at h 1.25 mm; u_r(b) -0.22 % and -0.10 %, then "
            "-0.06 % and -0.04 %; the paired mesh area 0.125 % under pi a L / 2 at h 2.5 mm. Gates: the contact "
            "pressure (normal_force_n over paired_area_mm2) within 3 % at order 1 and 1 % at order 2, u_r(b) within "
            "1 % and 0.5 %, every vertex pressing, paired_area_mm2 at most pi a L / 2 = 157.08 mm2 and within 1 % of "
            "it."),
    },
}
PATCH = 1e-9          # a state the elements represent exactly: rounding only (CT1, CT2, CT3, CT11, CT14a)


def face(name, body="body3", feature="extrude2", sketch="sketch1"):
    return f"{body}/{feature}/{sketch}/{name}"


def upper(name):
    return face(name, "body7", "extrude6", "sketch5")


LOW_SIDES = [face(f"side/{s}") for s in ("left", "right", "bottom", "top")]
UP_SIDES = [upper(f"side/r-{s}") for s in ("left", "right", "bottom", "top")]


def material(body, name):
    return {"op": "set_material", "body": body, **MATERIALS[name]}


def cond(kind, faces, **values):
    return {"op": "set_condition", "kind": kind, "faces": faces, **values}


def contact(slave, master):
    return {"op": "set_interface", "bodies": [slave, master], "state": "contact"}


def study(order, **extra):
    return {"kind": "structural", "element_order": order, **extra}


def uniform_expect(layers, pressure_pa, area_mm2, slave, tag):
    """The checks of a uniform stack (CT1, CT3, CT11, CT14a): every node's displacement is the closed form's, the
    pressure is the same at every slave vertex, every vertex presses, the force is pressure x area."""
    tops = O.stack_under_pressure(layers, pressure_pa)
    sign = -1.0 if slave == "lower" else 1.0           # the slave's outward normal is +z below, -z above
    return {
        "displacement_z_m": {"piecewise_linear_in_z": {"z_mm": [0.0] + [1e3 * sum(t for t, _, _ in layers[:i + 1])
                                                                   for i in range(len(layers))],
                                                       "value_m": [0.0] + tops},
                             "tol": {"abs_of_max": PATCH}},
        "displacement_xy_m": {"value": 0.0, "tol": {"abs_of_max": PATCH}},
        "contacts": {tag: {
            "normal_force_n": {"value": pressure_pa * area_mm2 * 1e-6, "tol": {"rel": PATCH}},
            "force_n": {"value": [0.0, 0.0, sign * pressure_pa * area_mm2 * 1e-6], "tol": {"abs_of_norm": PATCH}},
            "area_mm2": {"value": area_mm2, "tol": {"rel": PATCH}},
            "paired_area_mm2": {"value": area_mm2, "tol": {"rel": PATCH}},
            "pressing_vertices": "vertices",
            "pressure_pa_every_vertex": {"value": pressure_pa, "tol": {"rel": PATCH}},
            "max_gap_mm": {"max_of_max_displacement": PATCH},
            "max_overlap_mm": {"max_of_max_displacement": PATCH}}},
        "contact_work_j": {"max_of_load_work": PATCH},
        "warnings": "none"}


def build():
    m = MATERIALS
    cases = []
    stack = [(0.005, m["steel"]["young_modulus"], m["steel"]["poisson_ratio"])] * 2
    holding = [cond("symmetry", LOW_SIDES + UP_SIDES), cond("fixed", [face("start")])]

    # CT1: the uniform stack at both orders, the slave either way
    runs = []
    for order in (1, 2):
        for slave, first in (("lower", ("body3", "body7")), ("upper", ("body7", "body3"))):
            runs.append({"op": "run", "label": f"o{order}-{slave}", "interface": contact(*first), "study": study(order),
                         "h_mm": 2.5, "expect": uniform_expect(stack, 1e7, 100.0, slave, "~body3|body7")})
    cases.append({
        "id": "CT1", "criteria": [1, 2], "status": "registered",
        "title": "Two blocks pressed through a contact: a uniform sigma_zz = -p, p at every vertex, either slave",
        "start": "stack",
        "steps": [material("body3", "steel"), material("body7", "steel"), *holding,
                  cond("pressure", [upper("end")], pa=1e7), *runs,
                  {"op": "compare_runs", "labels": ["o1-lower", "o1-upper"], "field": "displacement",
                   "tol": {"abs_of_max": PATCH}},
                  {"op": "compare_runs", "labels": ["o2-lower", "o2-upper"], "field": "displacement",
                   "tol": {"abs_of_max": PATCH}}],
        "expect_text": (
            "Two 10 x 10 x 5 mm steel blocks (E 200 GPa, nu 0.3), body7 on body3, in contact over 100 mm2; the eight "
            "side faces held by symmetry, body3's bottom held, 10 MPa on body7's top; order 1 and order 2 at h 2.5 mm, "
            "with body3 and then body7 as the slave (the first body of the entry). Every layer is in uniaxial strain, "
            "sigma_zz = -p: u_z = -p z / E_oed, E_oed = E (1 - nu) / ((1 + nu)(1 - 2 nu)) = 269.2 GPa, -0.18571 um at "
            "the contact and -0.37143 um at the top; u_x = u_y = 0. The pressure is 10 MPa at every slave vertex, "
            "every vertex presses, normal_force_n is 1000 N and force_n is (0, 0, -1000) N on body3 as slave and "
            "(0, 0, +1000) N on body7; area_mm2 = paired_area_mm2 = 100. Each is exact in both element orders, so "
            "each is gated at 1e-9 (of the largest displacement for displacements, gaps and overlaps, of the load's "
            "work for contact_work_j, relative otherwise), and the two slaves give the same displacement within 1e-9 "
            "of the largest. No warning."),
    })

    # CT2: pulled apart
    d = 0.01
    runs = [{"op": "run", "label": f"o{order}", "interface": contact("body3", "body7"), "study": study(order),
             "h_mm": 2.5, "expect": {"contacts": {"~body3|body7": {
                 "normal_force_n": {"value": 0.0, "exact": True}, "force_n": {"value": [0.0, 0.0, 0.0], "exact": True},
                 "pressing_vertices": 0, "area_mm2": {"value": 0.0, "exact": True},
                 "max_gap_mm": {"value": d, "tol": {"rel": PATCH}}}},
                 "max_von_mises_pa": {"value": 0.0, "tol": {"abs": PATCH * 200e9 * d / 5}},
                 "body_max_displacement_mm": {"body3": {"value": 0.0, "tol": {"abs": PATCH * d}}},
                 "warnings": "none"}} for order in (1, 2)]
    cases.append({
        "id": "CT2", "criteria": [1], "status": "registered",
        "title": "CT1 pulled apart by a displacement of the top block: no force, no vertex pressing, the gap imposed",
        "start": "stack",
        "steps": [material("body3", "steel"), material("body7", "steel"), *holding,
                  cond("displacement", [upper("end")], dz=d), *runs],
        "expect_text": (
            "CT1's blocks and supports with body7's top moved up by dz = 0.01 mm instead of the pressure (held by "
            "its own supports: the side symmetry and the displacement), order 1 and 2 at h 2.5 mm. body7 translates "
            "rigidly: normal_force_n, force_n and area_mm2 are exactly 0 and no vertex presses (an open contact "
            "carries nothing, not a small force); max_gap_mm is 0.01 within 1e-9; no stress anywhere (von Mises at "
            "most 1e-9 of E d / H = 0.4 Pa) and body3 does not move (1e-9 of d)."),
    })

    # CT3: two materials in series
    series = [(0.005, m["steel_nu0"]["young_modulus"], 0.0), (0.005, m["aluminium_nu0"]["young_modulus"], 0.0)]
    tops = O.stack_under_pressure(series, 1e7)
    cases.append({
        "id": "CT3", "criteria": [1], "status": "registered",
        "title": "Steel and aluminium blocks in series, nu 0: the approach p (H1 / E1 + H2 / E2)",
        "start": "stack",
        "steps": [material("body3", "steel_nu0"), material("body7", "aluminium_nu0"), *holding,
                  cond("pressure", [upper("end")], pa=1e7)]
        + [{"op": "run", "label": f"o{order}", "interface": contact("body3", "body7"), "study": study(order),
            "h_mm": 2.5, "expect": uniform_expect(series, 1e7, 100.0, "lower", "~body3|body7")} for order in (1, 2)],
        "expect_text": (
            f"CT1's blocks with body3 steel (E 200 GPa) and body7 aluminium (E 70 GPa), both nu 0, 10 MPa on the top, "
            f"order 1 and 2 at h 2.5 mm. u_z = {tops[0] * 1e6:.5f} um at the contact (p H1 / E1) and "
            f"{tops[1] * 1e6:.5f} um at the top (p (H1 / E1 + H2 / E2)), linear in each block; 10 MPa at every "
            "vertex; 1000 N. Exact at both orders: gated at 1e-9 as CT1."),
    })

    # CT4: two cantilevers that slide
    beams = O.sliding_cantilevers(0.1, 0.01, 0.005, m["steel"]["young_modulus"], 10.0)
    g4 = MEASURED.get("CT4", {})
    cases.append({
        "id": "CT4", "criteria": [3], "status": "registered",
        "title": "Two stacked cantilevers that slide: the tip deflection F L^3 / (6 E I), four times the bonded one",
        "start": "beams",
        "steps": [material("body3", "steel"), material("body7", "steel"),
                  cond("fixed", [face("side/left"), upper("side/r-left")]),
                  cond("force", [upper("side/r-right")], fx=0, fy=0, fz=-10.0),
                  {"op": "run", "label": "contact", "interface": contact("body3", "body7"), "study": study(2),
                   "h_mm": 2.5, "expect": {
                       "tip_deflection_m": {"measure": "minus the mean u_z over body7's side/r-right face",
                                            "value": beams["tip_m"], "tol": {"rel": g4.get("tip_tol")}},
                       "slip_m": {"measure": "the mean, over the contact's slave vertices at x = 100 mm, of u_x of "
                                             "the master's coincident vertex minus the slave's",
                                  "value": -beams["slip_m"], "tol": {"rel": g4.get("slip_tol")}}}},
                  {"op": "run", "label": "bonded", "interface": None, "study": study(2), "h_mm": 2.5,
                   "expect": {"tip_deflection_m": {"measure": "as in the contact run",
                                                   "value": beams["bonded_tip_m"],
                                                   "tol": {"rel": g4.get("bonded_tol")}}}},
                  {"op": "ratio", "of": ["contact", "bonded"], "quantity": "tip_deflection_m",
                   "value": 4.0, "tol": {"rel": g4.get("ratio_tol")}}],
        "expect_text": g4.get("text", "(filled from the measurement)"),
    })

    # CT5: a core in a tube
    core = (m["aluminium"]["young_modulus"], m["aluminium"]["poisson_ratio"])
    tube = (m["steel"]["young_modulus"], m["steel"]["poisson_ratio"])
    lame = O.compound_cylinder(0.01, 0.02, core, tube, 1e7)
    g5 = MEASURED.get("CT5", {})
    core_face = lambda s: f"body3/revolve2/sketch1/{s}"
    tube_face = lambda s: f"body6/revolve5/sketch4/{s}"
    sym5 = [core_face(s) for s in ("start", "end", "side/top", "side/bottom")] + \
        [tube_face(s) for s in ("start", "end", "side/e-top", "side/e-bottom")]
    cases.append({
        "id": "CT5", "criteria": [3], "status": "registered",
        "title": "A solid aluminium cylinder in a steel tube under outer pressure: Lame's compound cylinder",
        "start": "core_in_tube",
        "steps": [material("body3", "aluminium"), material("body6", "steel"), cond("symmetry", sym5),
                  cond("pressure", [tube_face("side/e-right")], pa=1e7)]
        + [{"op": "run", "label": f"o{order}", "interface": contact("body3", "body6"), "study": study(order),
            "h_mm": 2.5, "expect": {
                "contact_pressure_pa": {"measure": "normal_force_n / paired_area_mm2 of ~body3|body6",
                                        "value": lame["contact_pa"], "tol": {"rel": g5.get(f"q_tol_o{order}")}},
                "outer_radial_displacement_m": {"measure": "the mean radial displacement of the nodes of body6's "
                                                           "side/e-right face",
                                                "value": lame["u_outer_m"], "tol": {"rel": g5.get(f"u_tol_o{order}")}},
                "contacts": {"~body3|body6": {"pressing_vertices": "vertices",
                                              "paired_area_mm2": {"value": 157.07963267948966,
                                                                  "at_most": True, "tol": {"rel": 0.01}}}}}}
           for order in (1, 2)],
        "expect_text": g5.get("text", "(filled from the measurement)"),
    })

    # the T on a plate: CT6, CT14b and CT15 (a full model; held by dx = dy = 0 on the cap's top, free to tip)
    def tee_steps(load):
        return [material("body3", "steel"), material("body7", "steel"), cond("fixed", [face("start")]),
                cond("displacement", ["body7/extrude10/sketch9/end"], dx=0, dy=0), load]
    boss_top = "body7/extrude13/sketch12/end"
    tee_text = ("A steel plate 40 x 20 x 5 mm (body3, bottom held) with a steel T standing on it (body7): a stem "
                "20 x 10 x 10 mm centred on the plate (its base, 200 mm2, the contact), a cap 40 x 10 x 5 mm on the "
                "stem and a boss 4 x 4 x 2 mm on the cap. The cap's top is held by dx = dy = 0, which holds the T "
                "against sliding and turning about z but leaves it free to tip about an axis in that face: only "
                "the contact holds it down and against tipping (section 11.6). ")
    # CT6: eccentric, part of the contact lifts; against the independent code on the same mesh
    cases.append({
        "id": "CT6", "criteria": [4], "status": "registered",
        "title": "An eccentric load on a T standing on a plate, part of the contact lifting: against an independent "
                 "code on the same mesh",
        "start": "tee_e6",
        "steps": tee_steps(cond("force", [boss_top], fx=0, fy=0, fz=-1000.0))
        + [{"op": "run", "label": f"o{order}", "interface": contact("body3", "body7"), "study": study(order),
            "h_mm": 2.0, "expect": {"contacts": {"~body3|body7": {
                "normal_force_n": {"value": 1000.0, "tol": {"rel": PATCH}},
                "force_n": {"value": [0.0, 0.0, -1000.0], "tol": {"abs_of_norm": PATCH}}}}}} for order in (1, 2)]
        + [{"op": "same_mesh_contact_reference", "label": f"o{order}", "reference": "cad_contact_reference.solve",
            "expect": {
                "area_mm2": {"tol": {"abs": "the width of the lift line, 10 mm, times the largest edge of the "
                                            "contact's slave triangles (one ring, section 11.8)"}},
                "pressing_vertices": {"differ_only_within": "one slave triangle of the boundary between the "
                                                           "reference's pressing and open vertices"},
                "max_gap_mm": {"tol": {"rel": "twice the reference's own change from this mesh to the run's mesh at "
                                              "half the size, and at least 0.05"}},
                "centre_of_pressure_x_mm": {"measure": "sum of p w x over sum of p w on the slave vertices of "
                                                       "field.contacts, w the vertex's third of its slave triangles",
                                            "value": 26.0, "tol": {"abs": "the largest edge of the contact's "
                                                                          "slave triangles"}},
                "if_mesh_not_whole": "not_compared"}} for order in (1, 2)],
        "expect_text": tee_text + (
            "1000 N down on the boss's top, its centre at x = 26 mm, 6 mm from the middle of the 20 mm base (beyond "
            "a third of the half-width, where a rigid block would start to lift); order 1 and 2 at h 2 mm. Statics: "
            "the contact's total force is 1000 N (1e-9) centred at x = 26 mm, nothing horizontal acting on the T. "
            "The record's mesh is solved again by cad_contact_reference.py (scikit-fem at the same order, node to "
            "node on the coincident contact nodes, a primal-dual active set), a discretization of the contact that "
            "need not be the engine's; so the area, the pressing vertices and the gap are compared at tolerances of "
            "the discretization, set here: the area within one ring of slave triangles along the 10 mm lift line "
            "(the record's area can overestimate by about that, section 11.8), the pressing vertices differing only "
            "next to the boundary of the reference's pressing set, max_gap_mm within twice the reference's own change "
            "between the run's mesh and the same model meshed at half the size (and at least 5 %), the centre of the "
            "vertex pressures within one edge of 26 mm. A record whose mesh cannot be read whole is reported as not "
            "compared, never as passed."),
    })

    # CT7: held only through the contact, with and without symmetry planes
    corner = [face("side/left"), face("side/bottom"), upper("side/r-left"), upper("side/r-bottom")]
    cases.append({
        "id": "CT7", "criteria": [5], "status": "registered",
        "title": "A block on a plate held only through the contact: contact_free without planes, solved with two",
        "start": "block_on_plate",
        "steps": [material("body3", "steel"), material("body7", "steel"), cond("fixed", [face("start")]),
                  cond("force", [upper("end")], fx=0, fy=0, fz=-1000.0), contact("body3", "body7"),
                  {"op": "refused", "label": "free", "study": study(1), "h_mm": 2.5, "code": "CAD_STRUCTURE_ANCHOR",
                   "params": {"reason": "contact_free", "bodies": ["body7"],
                              "free": [{"kind": "translation", "axis": "x"}, {"kind": "translation", "axis": "y"},
                                       {"kind": "rotation", "axis": "z", "point_mm": [5.0, 5.0, 10.0]}]}},
                  cond("symmetry", corner),
                  {"op": "run", "label": "held", "study": study(1), "h_mm": 2.5, "expect": {
                      "contacts": {"~body3|body7": {"normal_force_n": {"value": 1000.0, "tol": {"rel": PATCH}},
                                                    "force_n": {"value": [0.0, 0.0, -1000.0],
                                                                "tol": {"abs_of_norm": PATCH}}}}}}],
        "expect_text": (
            "A steel block 10 x 10 x 10 mm (body7) on a steel plate 30 x 30 x 5 mm (body3, bottom held) at the "
            "plate's corner, 1000 N down on the block's top, contact. Without more supports the block's "
            "translations along x and y and its rotation about z are free whatever the load (section 11.6, the "
            "check looks at supports and contacts only): refused before meshing with CAD_STRUCTURE_ANCHOR, reason "
            "contact_free, bodies [body7], free those three, the rotation about the block's centroid (5, 5, 10) mm "
            "as version 11 section 9 writes it. With symmetry on the two planes x = 0 and y = 0 (both bodies' faces "
            "there) it is held and solves: normal_force_n 1000 N and force_n (0, 0, -1000) N on body3 (1e-9)."),
    })

    # CT8: pulled up
    cases.append({
        "id": "CT8", "criteria": [5], "status": "registered",
        "title": "A block held only through the contact, pulled up: contact_lifts with the translation along z",
        "start": "block_on_plate",
        "steps": [material("body3", "steel"), material("body7", "steel"), cond("fixed", [face("start")]),
                  cond("symmetry", corner), cond("force", [upper("end")], fx=0, fy=0, fz=1000.0),
                  contact("body3", "body7"),
                  {"op": "refused", "label": "lifts", "study": study(1), "h_mm": 2.5, "code": "CAD_STRUCTURE",
                   "params": {"reason": "contact_lifts", "bodies": ["body7"],
                              "free": [{"kind": "translation", "axis": "z"}]}}],
        "expect_text": (
            "CT7's block held by the two symmetry planes, 1000 N up on its top. The check before the solve passes "
            "(every contact point counted as pressing holds z); after the solve no point presses and nothing holds "
            "the block along z: refused with CAD_STRUCTURE, reason contact_lifts, bodies [body7], free the "
            "translation along z (the planes hold the rest)."),
    })

    # CT9: waits for the user's answer on the other study kinds (section 11.14, U1 to U3)
    cases.append({
        "id": "CT9", "criteria": [6], "status": "registered", "title": "Other study kinds with a contact pair",
        "start": "stack", "steps": [], "pending": "the user's answers to section 11.14 U1 to U3",
        "expect_text": "Left empty until the user decides what a contact pair means in heat, electric, Joule, modes and "
                       "thermo_structural studies (section 11.14); registered then, before the solve of those kinds."})

    # CT10: nothing changes without a contact entry
    cases.append({
        "id": "CT10", "criteria": [6], "status": "registered",
        "title": "Documents without a contact entry give every record bit for bit as before section 11",
        "start": None,
        "steps": [{"op": "records_unchanged", "corpora": [
            "cad_structure_cases.json", "cad_physics_cases.json", "cad_assembly_cases.json", "cad_coupling_cases.json",
            "cad_modes_cases.json"], "before": "the main commit the contact solve starts from",
            "compare": "every record's values, field and surface, bit for bit; the embedded document, the run ID "
                       "and the times excluded"}],
        "expect_text": (
            "Every wired case of the structural, physics, assembly, coupling and modes corpora is run on the main "
            "commit the contact solve starts from and on the contact build, with the same worker and mesher; every "
            "record's values, field and surface are equal bit for bit (section 11.3), the run ID and times excluded."),
    })

    # CT11: an assembly of two instances, one turned
    cases.append({
        "id": "CT11", "criteria": [1, 7], "status": "registered",
        "title": "Two instances of one block stacked in contact in an assembly, the upper turned: as CT1",
        "parts": {"partdef1": "block"},
        "steps": [{"op": "add_instance", "instance": "inst1", "part": "partdef1"},
                  {"op": "add_instance", "instance": "inst2", "part": "partdef1",
                   "placement": {"translation": [10, 0, 5], "rotation": {"axis": [0, 0, 1], "angle": 90}}},
                  {"op": "add_constraint", "constraint": {"id": "ac5", "kind": "fixed", "instance": "inst1"}},
                  {"op": "add_constraint", "constraint": {"id": "ac6", "kind": "fixed", "instance": "inst2"}},
                  {"op": "set_body", "body": "partdef1:body3", "thermal_conductivity": 10.0, **MATERIALS["steel"]},
                  cond("symmetry", [f"{i}:{f}" for i in ("inst1", "inst2") for f in LOW_SIDES]),
                  cond("fixed", ["inst1:" + face("start")]), cond("pressure", ["inst2:" + face("end")], pa=1e7),
                  {"op": "set_interface", "bodies": ["inst1:body3", "inst2:body3"], "state": "contact"}]
        + [{"op": "run", "label": f"o{order}", "study": study(order), "h_mm": 2.5,
            "expect": uniform_expect(stack, 1e7, 100.0, "lower", "~inst1:body3|inst2:body3")} for order in (1, 2)],
        "expect_text": (
            "An assembly of one part, a 10 x 10 x 5 mm steel block, placed twice: inst1 at the origin and inst2 "
            "turned 90 degrees about z and moved by (10, 0, 5) mm, so that it lies exactly on inst1 with its faces "
            "renamed by the turn. A contact between inst1:body3 and inst2:body3 (instance-qualified IDs, section "
            "11.2), the side faces of both held by symmetry, inst1's bottom held, 10 MPa on inst2's top: CT1's "
            "values at both orders, gated at 1e-9, with the tag of the qualified IDs."),
    })

    # CT12: the refusals
    cases.append({
        "id": "CT12", "criteria": [8], "status": "registered",
        "title": "The refusals of sections 11.2 and 11.9: code, path and params",
        "start": "stack",
        "steps": [material("body3", "steel"), material("body7", "steel"), *holding,
                  cond("pressure", [upper("end")], pa=1e7)]
        + [{"op": "refused", **r} for r in [
            {"interface": {"op": "set_interface", "bodies": ["body3", "body7"], "state": "sliding"},
             "study": study(1), "h_mm": 2.5, "code": "CAD_SCHEMA", "path": "/interfaces/0/state",
             "why": "a state that is not a value of the grammar"},
            {"interface": contact("body3", "body7"), "document_version": 16, "study": {"kind": "structural"},
             "h_mm": 2.5, "code": "CAD_SCHEMA", "path": "/interfaces/0/state",
             "why": "contact in a version 16 document"},
            {"interface": contact("body3", "body7"), "study": {"kind": "thermo_structural",
                                                               "reference_kelvin": 300.0},
             "h_mm": 2.5, "code": "CAD_STRUCTURE", "params": {"reason": "contact_kind"},
             "why": "a thermo_structural study with a contact pair (section 11.4)"},
            {"interface": contact("body3", "body7"), "env": {"OPENPHYSICS_CAD_MEMORY_LIMIT_MB": "the run's memory "
                                                                  "count minus 100, read from the contact_memory "
                                                                  "refusal of a first run at 1 MB"},
             "study": study(2), "h_mm": 1.0, "code": "CAD_STRUCTURE",
             "params": {"reason": "contact_memory", "unknowns": "> 0", "contact_vertices": "> 0",
                        "need_mb": "> limit_mb", "limit_mb": "as set", "element_order": 2},
             "why": "the count above the run's memory (section 11.10); the count's figures are not fixed yet"}]],
        "expect_text": (
            "On CT1's document: a state 'sliding' is refused with CAD_SCHEMA at /interfaces/0/state; so is "
            "'contact' in a version 16 document; a thermo_structural study with the contact pair with CAD_STRUCTURE, "
            "reason contact_kind; a run whose memory count is above its limit with contact_memory and its params, the "
            "limit set below the count the refusal itself reports (section 11.10 fixes no figure yet). "
            "contact_free and contact_lifts are CT7's and CT8's. contact_settle, contact_missed and the record "
            "check (reason contact) are the engine's and the server's own failures and are not made to happen here; "
            "their tests are theirs."),
    })

    # CT13: an imported STEP pair at order 2
    cases.append({
        "id": "CT13", "criteria": [4], "status": "registered",
        "title": "An imported two-layer strip with its layers in contact at order 2: against the independent code",
        "start": "step:truck_two_layer_strip.step",
        "bodies": ["post", "lower", "upper"],
        "steps": [material("body0", "steel"), material("body1", "steel"), material("body2", "steel"),
                  cond("symmetry", ["the planar faces of lower and upper at x = 0"]),
                  cond("symmetry", ["the planar faces of lower and upper at y = 0"]),
                  cond("displacement", ["the planar face of post at z = -0.2"], dz=0),
                  cond("pressure", ["the planar face of upper at z = 2"], pa=1e6),
                  contact("body1", "body2"),
                  {"op": "run", "label": "o2", "study": study(2), "h_mm": 0.5, "expect": {
                      "contacts": {"~body1|body2": {"normal_force_n": {"value": "1 MPa times the area of the face "
                                                                                "the pressure is on",
                                                                       "tol": {"rel": PATCH}}}}}},
                  {"op": "same_mesh_contact_reference", "label": "o2", "reference": "cad_contact_reference.solve",
                   "expect": {"max_displacement_mm": {"tol": {"rel": 1e-3}},
                              "area_mm2": {"tol": {"abs": "one ring, as CT6"}},
                              "pressing_vertices": {"differ_only_within": "one slave triangle of the reference's "
                                                                          "pressing set's boundary"},
                              "if_mesh_not_whole": "not_compared"}}],
        "expect_text": (
            "tests/simcase/data/cad_step/truck_two_layer_strip.step imported (a quarter strip 20 x 2.5 mm, two 1 mm "
            "layers on a post), all steel, the layers in contact (lower the slave), symmetry on x = 0 and y = 0, the "
            "post's bottom held in z, 1 MPa on the upper layer's top; order 2 at h 0.5 mm. The contact's force is the "
            "pressure's (1e-9). The record's mesh solved again by cad_contact_reference.py: the largest displacement "
            "within 1e-3 (two discretizations of the same constraint on coincident nodes, which a pressed flat "
            "contact leaves nearly alike; 1e-3 leaves the engine its own pressure space), the area within one ring "
            "and the pressing vertices differing only next to the reference's boundary. Faces are named in words and "
            "found on the replayed model by the runner (the imported faces have no sketch names)."),
    })

    # CT14: held by own supports as well
    top_d = O.stack_under_pressure(stack, 1e7)[1]
    p14, _ = O.stack_under_displacement(stack, top_d)
    cases.append({
        "id": "CT14", "criteria": [5], "status": "registered",
        "title": "Every group also held by its own supports: the answer of a solve that counts only the supports",
        "start": "stack",
        "steps": [material("body3", "steel"), material("body7", "steel"), *holding,
                  cond("displacement", [upper("end")], dz=top_d * 1e3),
                  {"op": "run", "label": "stack", "interface": contact("body3", "body7"), "study": study(1),
                   "h_mm": 2.5, "expect": uniform_expect(stack, p14, 100.0, "lower", "~body3|body7")},
                  {"op": "start", "fixture": "tee_e6"}]
        + tee_steps(cond("displacement", [boss_top], dz=-0.001))
        + [{"op": "run", "label": "tee", "interface": contact("body3", "body7"), "study": study(1), "h_mm": 2.0,
            "expect": {}},
           {"op": "same_mesh_contact_reference", "label": "tee", "reference": "cad_contact_reference.solve",
            "expect": {"max_displacement_mm": {"tol": {"rel": 1e-3}},
                       "normal_force_n": {"tol": {"rel": 1e-3}},
                       "area_mm2": {"tol": {"abs": "one ring, as CT6"}}, "if_mesh_not_whole": "not_compared"}}],
        "expect_text": (
            f"CT1's stack with body7's top moved by dz = {top_d * 1e6:.5f} um (CT1's top displacement) instead of "
            "the pressure, so that each body is held by its own supports: the pressure is then 10 MPa, everything "
            "as CT1 (1e-9). And CT6's T with its boss's top moved by dz = -0.001 mm besides dx = dy = 0 on the cap: "
            "held by its own supports, it is compared with the independent code on the same mesh (the largest "
            "displacement and the force within 1e-3, the area within one ring): section 11.6's same answer where "
            "the supports hold every group."),
    })

    # CT15: tipping, inside and outside the base
    cases.append({
        "id": "CT15", "criteria": [5], "status": "registered",
        "title": "A vertical force at e from the base's middle: statics inside the base, contact_lifts outside",
        "start": "tee_e6",
        "steps": tee_steps(cond("force", [boss_top], fx=0, fy=0, fz=-1000.0))
        + [{"op": "run", "label": "inside", "interface": contact("body3", "body7"), "study": study(1), "h_mm": 2.0,
            "expect": {"contacts": {"~body3|body7": {"normal_force_n": {"value": 1000.0, "tol": {"rel": PATCH}}}},
                       "centre_of_pressure_x_mm": {"measure": "as CT6", "value": 26.0,
                                                   "tol": {"abs": "the largest edge of the contact's slave "
                                                                  "triangles"}},
                       "reported": ["pressing_vertices", "area_mm2", "max_gap_mm"]}},
           {"op": "start", "fixture": "tee_e12"}]
        + tee_steps(cond("force", [boss_top], fx=0, fy=0, fz=-1000.0))
        + [{"op": "refused", "label": "outside", "interface": contact("body3", "body7"), "study": study(1),
            "h_mm": 2.0, "code": "CAD_STRUCTURE",
            "params": {"reason": "contact_lifts", "bodies": ["body7"],
                       "free": [{"kind": "rotation", "axis": "y", "point_mm": "not gated (section 11.14 list)"}]}}],
        "expect_text": (
            tee_text + "1000 N down on the boss, once with its centre at e = 6 mm from the middle of the base "
            "(half-width a = 10 mm) and once at e = 12 mm, beyond the base. Inside: the run solves, the contact's "
            "force is 1000 N (1e-9) with its centre at e (from field.contacts, within one edge), part of the contact "
            "may lift (reported). Outside: no equilibrium, refused with CAD_STRUCTURE, reason contact_lifts, bodies "
            "[body7] and the tipping rotation about y; the point of that rotation is not gated until the contract "
            "says which point it is."),
    })
    return cases, lame, beams


def fixtures():
    return {
        "stack": stacked((10, 10, 5), (10, 10, 5)),
        "beams": stacked((100, 10, 5), (100, 10, 5)),
        "block_on_plate": stacked((30, 30, 5), (10, 10, 10)),
        "tee_e6": tee_on_plate((40, 20, 5), (20, 10, 10), (40, 10, 5), (4, 4, 2), 26.0),
        "tee_e12": tee_on_plate((40, 20, 5), (20, 10, 10), (40, 10, 5), (4, 4, 2), 32.0),
        "core_in_tube": core_in_tube(10, 20, 10),
        "block": box(10, 10, 5),
    }


def corpus():
    cases, _, _ = build()
    return {
        "format": "openphysics-cad-contact-cases",
        "version": 1,
        "registered": "2027-01-01",
        "registered_against": "contract version 17 section 11, draft (claude/cad17-contact-contract bf847f0e00), "
                              "before any code of its solve",
        "page": "docs/packages/simcase/cad_contact_acceptance.md",
        "about": "Frictionless contact between CAD bodies (contract version 17 section 11): references from closed "
                 "forms, statics and an independent finite element code. Registered before implementation.",
        "units": "SI in materials, conditions other than dx, dy, dz and results unless a key says mm; geometry, "
                 "h_mm and dx, dy, dz in millimetres.",
        "materials": MATERIALS,
        "criteria": {
            "1": "A contact passes a uniform state exactly, at both orders, whichever body is the slave.",
            "2": "The record's contact values (force, area, pressing vertices, pressure, gap, overlap, work) are "
                 "consistent with the solve.",
            "3": "Sliding and curved contacts meet beam theory and Lame's compound cylinder within their 3D gap.",
            "4": "A partly lifting contact agrees with an independent code on the same mesh at the discretization's "
                 "tolerances.",
            "5": "Supports and contacts together hold a group, as section 11.6 says before and after the solve.",
            "6": "Nothing changes without a contact entry; the other study kinds treat a pair as the user decides.",
            "7": "An assembly's instance bodies are paired as a part's bodies.",
            "8": "The refusals of sections 11.2 and 11.9 give their code, path and params.",
        },
        "steps": {
            "set_material": "A material for the body (version 11 section 4; thermal_conductivity 10 W/(m K) added "
                            "by the runner, as the modes corpus does).",
            "set_condition": "A structural condition on faces; a face named in words is found on the replayed model "
                             "by the runner as the words say.",
            "set_interface": "A pair's state (section 11.2); in a run step, the interface entry the run uses, None "
                             "for none (bonded).",
            "start": "Continue from a fixture, the conditions cleared.",
            "run": "Run the study at h_mm and check expect against the record.",
            "refused": "Run and expect the refusal's code and path or params; a params value written as a phrase is "
                       "computed by the runner as it says.",
            "compare_runs": "Compare a field of two runs on the same mesh.",
            "ratio": "The ratio of a quantity of two runs.",
            "same_mesh_contact_reference": "Solve the record's mesh again with cad_contact_reference.solve and compare.",
            "records_unchanged": "Run corpora before and after and compare their records.",
            "add_instance": "As the assembly corpus (cad_assembly_cases.json).",
            "add_constraint": "As the assembly corpus.",
            "set_body": "As the assembly corpus.",
        },
        "tolerances": {
            "rel": "|got - value| <= tol * |value|",
            "abs": "|got - value| <= tol",
            "abs_of_max": "|got - value| <= tol * the largest displacement magnitude of the run",
            "abs_of_norm": "|got - value| (vector) <= tol * |value|",
            "max_of_max_displacement": "got <= tol * the largest displacement magnitude of the run (mm)",
            "max_of_load_work": "|got| <= tol * load_work_j",
            "exact": "got == value",
        },
        "fixtures": fixtures(),
        "cases": cases,
    }


def main():
    text = json.dumps(corpus(), indent=1, ensure_ascii=False) + "\n"
    if "--check" in sys.argv:
        sys.exit(0 if OUT.read_text(encoding="utf-8") == text else 1)
    OUT.write_text(text, encoding="utf-8")


if __name__ == "__main__":
    main()
