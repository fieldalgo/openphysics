# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Writes cad_buckling_cases.json, the acceptance corpus of linear buckling studies of CAD parts (contract version 17
section 17), registered before the solve is built (2027-01-02, against claude/cad26-buckling ff54121912).

    python tests/simcase/cad_buckling_values.py           # rewrite the corpus
    python tests/simcase/cad_buckling_values.py --check   # exit 1 if the file differs from what this writes

References are closed forms (Euler's column with Timoshenko's shear correction, a wide plate in plane strain, Greenhill's
standing column), a one-dimensional column (cad_buckling_reference.column_factor: a stepped column, a column under its
weight and a top load) and the independent three-dimensional solve on the record's own mesh
(cad_buckling_reference.same_mesh_buckling). No gate is set from a result of the solve under test; the server's own
measurements (section 17.9) are not used either.

Gates (the corpus's rule, fixed before any run):
- against the same-mesh independent solve: each factor within 1e-6 (the two solve one matrix problem; what is left is
  the eigensolvers' tolerance), and the space of each group of equal factors' shapes within 1e-4 rad (their largest
  principal angle, at the mesh's vertices);
- against a closed form or the one-dimensional column: twice the same-mesh independent solve's own difference from it on
  the run's mesh, at least FLOOR and at most CAP (the floor keeps a mesh that happens to land on the closed form from
  gating at zero; the cap keeps a part the closed form does not fit from passing: the corpus test checks, for every
  closed form here, that the independent solve on a structured mesh of the same part stands within CAP / 2 of it);
- equal factors of a symmetric part (a square column's two directions, a tube's): apart by at most twice the
  independent solve's own split on the run's mesh, at least PAIR and at most PAIR_CAP;
- the factors of separated bodies: the runs listing each alone, within SAME (separate eigensolves);
- the stress at a factor: each body's max_von_mises_pa times the factor within 1e-12 (section 17.6 defines it so), and
  the prestress the structural record of the same study at order 2 within 1e-9 of each value's scale (section 17.7)."""
import copy
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
import cad_buckling_reference as R
import cad_listed_split_values as L

OUT = HERE / "cad_buckling_cases.json"
FLOOR, CAP = 0.001, 0.01
# equal factors: twice the independent solve's own split on the run's mesh, at least PAIR (twice the 8.4e-5 it
# measured on one structured square column) and at most PAIR_CAP (twice the 2.27e-4 it gives on another, skfem's
# 2 x 2 x 40 tensor mesh, rounded up: a symmetric part's pair splits with the mesh, not only with the solve)
PAIR, PAIR_CAP = 2e-4, 1e-3
SAME = 1e-6
ANGLE = 1e-4
STEEL = {"young_modulus": 200e9, "poisson_ratio": 0.3, "density": 7850.0}
ALUMINIUM = {"young_modulus": 70e9, "poisson_ratio": 0.33, "density": 2700.0}
POLYMER = {"young_modulus": 3e9, "poisson_ratio": 0.35, "density": 1200.0}


def face(name, body="body3", feature="extrude2", sketch="sketch1"):
    return f"{body}/{feature}/{sketch}/{name}"


def revolved_tube(r_in, r_out, length):
    """One body (body3): the ring r_in to r_out mm in (r, y), y 0 to length mm, revolved through 360 degrees about y.
    Its faces: body3/revolve2/sketch1/side/e0 (the bottom, y = 0), .../e1 (outside), .../e2 (top), .../e3 (bore)."""
    import cad_contact_values as C
    pts = [(r_in, 0), (r_out, 0), (r_out, length), (r_in, length)]
    return {"format": "openphysics-cad", "version": 5, "name": "Tube", "unit": "mm", "next_id": 4, "workplanes": [],
            "commands": [C._poly("sketch1", "", pts),
                         {"op": "revolve", "id": "revolve2", "sketch": "sketch1", "body": "body3", "operation": "new",
                          "axis": "y", "angle": 360, "flip": False}],
            "conditions": []}


def fixtures():
    top = face("end")
    return {
        # a column 10 x 10 mm, 200 mm long along z (body3: x, y 0 to 10, z 0 to 200)
        "column": L.box(10, 10, 200),
        # a wide thin plate standing as a column: 2 mm thick (x), 20 mm wide (y), 100 mm long (z)
        "wide_plate": L.box(2, 20, 100),
        # a tube, outer radius 10 mm, wall 1 mm, 200 mm long along y
        "tube": revolved_tube(9, 10, 200),
        # two halves of the column stacked and bonded: body3 z 0 to 100, body8 z 100 to 200
        "stacked": L.boxes((10, 10, 100), [("body8", top, 0, 0, (10, 10, 100))]),
        # two columns side by side touching on x = 10 mm: body3 (x 0 to 10) 200 mm long, body8 (x 10 to 20) 150 mm
        "side_by_side": L.boxes((10, 10, 200), [("body8", "XY", 10, 0, (10, 10, 150))]),
        # a plate 40 x 100 x 2 mm pressed along its length (y), x 0 to 40, y 0 to 100, z 0 to 2
        "plate": L.box(40, 100, 2),
        # a block that another presses through a contact: body3 (10 x 10 x 10) under body8 (10 x 10 x 100)
        "on_block": L.boxes((10, 10, 10), [("body8", top, 0, 0, (10, 10, 100))]),
    }


def material(body, props, **extra):
    return {"op": "set_material", "body": body, **props, **extra}


def cond(kind, faces, **values):
    return {"op": "set_condition", "kind": kind, "faces": faces, **values}


def study(count=4, order=2, **keys):
    out = {"kind": "buckling", "count": count}
    if order is not None:
        out["element_order"] = order
    out.update(keys)
    return out


def ei_square(young, side_m):
    return young * side_m ** 4 / 12


def closed_forms():
    """The closed forms and one-dimensional columns the cases compare with, in SI (factors at the corpus's loads)."""
    e, nu = STEEL["young_modulus"], STEEL["poisson_ratio"]
    a, length = 0.01, 0.2
    area = a * a
    column = R.euler_shear(e, nu, a ** 4 / 12, area, length, 2.0, R.shear_coefficient_rectangle(nu)) / (area * 1e6)
    # the wide plate in plane strain: E / (1 - nu^2) in bending, the shear modulus unchanged, the rectangle's
    # coefficient 5/6 of a thin strip
    t, b, lp = 0.002, 0.02, 0.1
    ep = e / (1 - nu ** 2)
    p = math.pi ** 2 * ep * (b * t ** 3 / 12) / (4 * lp ** 2)
    g = e / (2 * (1 + nu))
    plate = p / (1 + p / (5 / 6 * g * b * t)) / (b * t * 1e6)
    # the stacked column: steel foot, aluminium top, 1 MPa on its top
    stacked = R.column_factor([(0.1, ei_square(e, a)), (0.1, ei_square(ALUMINIUM["young_modulus"], a))],
                              area * 1e6)[0]
    # the column under its weight alone (10,000 m/s2 along -z), and with 50 MPa on its top
    accel = 1e4
    q = STEEL["density"] * accel * area
    greenhill = R.GREENHILL * ei_square(e, a) / (q * length ** 3)
    weight_top = R.column_factor([(length, ei_square(e, a))], 50e6 * area, [q])[0]
    return {"column": column, "wide_plate": plate, "stacked": stacked, "greenhill": greenhill,
            "weight_top": weight_top, "acceleration": accel}


CF = closed_forms()


# BU8: steel bonded beside a polymer, only the steel's top pressed, so that the polymer is stressed only through the
# bond and far less than the steel. The yield strengths stand far from the largest stresses at the first factor that
# the independent solve gives on the same document (section 17.6's stress_at_factor_1_pa: a largest stress, which stands
# at the bonded foot and grows with the mesh), measured at h 5 mm (the case's size) and 2.5 mm, 2027-01-02. A first
# design, steel beside aluminium both pressed, left no room: the aluminium's largest stress (74.7 and 85.2 MPa) stood
# within 1.6 times the steel's (119.4 and 123.6 MPa), so no one strength sat far from both.
YIELD = {
    "measured_largest_pa": {"h5": {"body3": 109.86e6, "body8": 2.29e6, "factor": 104.4728, "tetrahedra": 3980},
                            "h2.5": {"body3": 116.42e6, "body8": 2.82e6, "factor": 104.4288, "tetrahedra": 20181}},
    # no warning: the steel's strength 3.4 times its largest stress at h 2.5 mm, the polymer's 7.1 times its own and
    # 5.5 times under the steel's (a check that compared the part's largest stress with the polymer's strength warns)
    "quiet": {"steel": 400e6, "polymer": 20e6},
    # a warning for the steel only: its strength 2.2 times under its largest stress at h 5 mm (which only grows)
    "steel_warns": {"steel": 50e6, "polymer": 20e6},
}


def column_setup(fixture="column", props=STEEL, base="start", top="end", **extra):
    return [{"op": "start", "fixture": fixture}, material("body3", props, **extra), cond("fixed", [face(base)]),
            cond("pressure", [face(top)], pa=1e6)]


def same_mesh(label, groups, count=4):
    return {"op": "same_mesh_buckling", "label": label, "count": count,
            "expect": {"factors": {"tol_rel": SAME}, "shape_spaces": {"groups": groups, "angle_rad": ANGLE}}}


def stress_checks():
    return {"stress_at_factor": {"tol_rel": 1e-12}}


def build():
    cases = []
    # BU1: the slender column, fixed-free, against Euler with shear; its two directions equal; the prestress the
    # structural record's; the stress at each factor as section 17.6 defines it
    steps = column_setup()
    for h in (5.0, 2.5):
        tag = f"h{h:g}"
        steps += [{"op": "run", "label": f"structural-{tag}", "study": {"kind": "structural", "element_order": 2},
                   "h_mm": h},
                  {"op": "run", "label": tag, "study": study(4), "h_mm": h,
                   "expect": {"closed_form": {"factors": [1, 2], "value": CF["column"], "floor": FLOOR, "cap": CAP},
                              "equal_pair": {"factors": [1, 2], "floor": PAIR, "cap": PAIR_CAP},
                              "prestress_as": {"run": f"structural-{tag}", "tol_of_scale": 1e-9},
                              **stress_checks()}},
                  same_mesh(tag, [[1, 2], [3, 4]])]
    cases.append({"id": "BU1", "status": "registered", "steps": steps,
                  "title": "A slender column fixed at its foot: Euler with shear, its two directions equal"})

    # BU2: the wide thin plate as a column, its side faces held normal to themselves: plane strain, E / (1 - nu^2)
    steps = [{"op": "start", "fixture": "wide_plate"}, material("body3", STEEL), cond("fixed", [face("start")]),
             cond("symmetry", [face("side/bottom")]), cond("symmetry", [face("side/top")]),
             cond("pressure", [face("end")], pa=1e6)]
    for h in (5.0, 2.0):
        tag = f"h{h:g}"
        steps += [{"op": "run", "label": tag, "study": study(2), "h_mm": h,
                   "expect": {"closed_form": {"factors": [1], "value": CF["wide_plate"], "floor": FLOOR, "cap": CAP},
                              **stress_checks()}},
                  same_mesh(tag, [[1], [2]], count=2)]
    cases.append({"id": "BU2", "status": "registered", "steps": steps,
                  "title": "A wide thin plate standing as a column, its sides held normal to themselves: plane strain"})

    # BU3: the tube, its section measured on its own straight-edged mesh
    steps = [{"op": "start", "fixture": "tube"}, material("body3", STEEL),
             cond("fixed", [face("side/e0", feature="revolve2")]),
             cond("pressure", [face("side/e2", feature="revolve2")], pa=1e6)]
    for h in (5.0, 2.0):
        tag = f"h{h:g}"
        steps += [{"op": "run", "label": tag, "study": study(4), "h_mm": h,
                   "expect": {"closed_form_measured": {"factors": [1, 2], "axis": 1, "length_m": 0.2, "effective": 2.0,
                                                       "kappa": "thin_tube", "pressure_pa": 1e6, "floor": FLOOR,
                                                       "cap": CAP},
                              "equal_pair": {"factors": [1, 2], "floor": PAIR, "cap": PAIR_CAP}, **stress_checks()}},
                  same_mesh(tag, [[1, 2], [3, 4]])]
    cases.append({"id": "BU3", "status": "registered", "steps": steps,
                  "title": "A tube fixed at its foot: Euler with shear on the section its straight-edged mesh has"})

    # BU4: two materials bonded in series
    steps = [{"op": "start", "fixture": "stacked"}, material("body3", STEEL), material("body8", ALUMINIUM),
             cond("fixed", [face("start")]), cond("pressure", [face("end", "body8", "extrude6", "sketch5")], pa=1e6)]
    for h in (5.0, 2.5):
        tag = f"h{h:g}"
        steps += [{"op": "run", "label": tag, "study": study(4), "h_mm": h,
                   "expect": {"closed_form": {"factors": [1, 2], "value": CF["stacked"], "floor": FLOOR, "cap": CAP},
                              "equal_pair": {"factors": [1, 2], "floor": PAIR, "cap": PAIR_CAP}, **stress_checks()}},
                  same_mesh(tag, [[1, 2], [3, 4]])]
    cases.append({"id": "BU4", "status": "registered", "steps": steps,
                  "title": "Steel and aluminium halves bonded in series as one column: the stepped column"})

    # BU5: the column standing under its weight alone, and under its weight and a top load (one factor for all)
    g = [0.0, 0.0, -CF["acceleration"]]
    steps = [{"op": "start", "fixture": "column"}, material("body3", STEEL), cond("fixed", [face("start")])]
    steps += [{"op": "run", "label": "weight", "study": study(4, acceleration_m_s2=g), "h_mm": 5.0,
               "expect": {"closed_form": {"factors": [1, 2], "value": CF["greenhill"], "floor": FLOOR, "cap": CAP},
                          "equal_pair": {"factors": [1, 2], "floor": PAIR, "cap": PAIR_CAP}, **stress_checks()}},
              same_mesh("weight", [[1, 2], [3, 4]])]
    steps += [cond("pressure", [face("end")], pa=50e6),
              {"op": "run", "label": "weight-top", "study": study(4, acceleration_m_s2=g), "h_mm": 5.0,
               "expect": {"closed_form": {"factors": [1, 2], "value": CF["weight_top"], "floor": FLOOR, "cap": CAP},
                          "equal_pair": {"factors": [1, 2], "floor": PAIR, "cap": PAIR_CAP}, **stress_checks()}},
              same_mesh("weight-top", [[1, 2], [3, 4]])]
    cases.append({"id": "BU5", "status": "registered", "steps": steps,
                  "title": "The column under its weight alone (Greenhill) and under its weight and a top load"})

    # BU6: separated bodies, and listed bodies: each body's factors are its own, the pair's the union
    q = ("body8", "extrude6", "sketch5")
    steps = [{"op": "start", "fixture": "side_by_side"}, material("body3", STEEL), material("body8", STEEL),
             {"op": "set_interface", "bodies": ["body3", "body8"], "state": "separated"},
             cond("fixed", [face("start")]), cond("fixed", [face("start", *q)]),
             cond("pressure", [face("end")], pa=1e6), cond("pressure", [face("end", *q)], pa=1e6)]
    steps += [{"op": "run", "label": f"alone-{b}", "study": study(4, bodies=[b]), "h_mm": 5.0} for b in ("body3", "body8")]
    steps += [{"op": "run", "label": "pair", "study": study(8), "h_mm": 5.0,
               "expect": {"union_of": {"runs": ["alone-body3", "alone-body8"], "tol_rel": SAME}, **stress_checks()}},
              same_mesh("pair", [[1, 2], [3, 4], [5, 6], [7, 8]], count=8)]
    cases.append({"id": "BU6", "status": "registered", "steps": steps,
                  "title": "Two separated columns, and each listed alone: the pair's factors are both columns' own"})

    # BU7: a thin plate, against the independent solve on its own mesh only (no closed form fits its supports)
    steps = [{"op": "start", "fixture": "plate"}, material("body3", STEEL), cond("fixed", [face("side/bottom")]),
             cond("pressure", [face("side/top")], pa=1e6)]
    for h in (5.0, 2.5):
        tag = f"h{h:g}"
        steps += [{"op": "run", "label": tag, "study": study(4), "h_mm": h, "expect": stress_checks()},
                  same_mesh(tag, [[1], [2], [3], [4]])]
    cases.append({"id": "BU7", "status": "registered", "steps": steps,
                  "title": "A thin plate pressed along its length: the independent solve on its own mesh"})

    # BU8: the yield warning judged per material; BU9: a first factor under 1
    steps = [{"op": "start", "fixture": "side_by_side_200"}, material("body3", STEEL), material("body8", POLYMER),
             cond("fixed", [face("start")]), cond("fixed", [face("start", *q)]), cond("pressure", [face("end")], pa=1e6)]
    for name in ("quiet", "steel_warns"):
        y = YIELD[name]
        steps += [{"op": "set_yield", "body": "body3", "yield_strength": y["steel"]},
                  {"op": "set_yield", "body": "body8", "yield_strength": y["polymer"]},
                  {"op": "run", "label": name, "study": study(2), "h_mm": 5.0,
                   "expect": {"yield_warning": {"bodies": [] if name == "quiet" else ["body3"]},
                              **stress_checks()}}]
    cases.append({"id": "BU8", "status": "registered", "steps": steps,
                  "title": "Steel and a polymer bonded side by side: each body judged against its own yield strength"})
    steps = column_setup(top="end")
    steps[-1] = cond("pressure", [face("end")], pa=200e6)
    steps += [{"op": "run", "label": "below", "study": study(2), "h_mm": 5.0,
               "expect": {"below_load": {"factor_below": 1.0}, **stress_checks()}},
              same_mesh("below", [[1, 2]], count=2)]
    cases.append({"id": "BU9", "status": "registered", "steps": steps,
                  "title": "The column under 200 MPa: a first factor under 1 is a warning, and the answer stands"})

    # BU10: refusals, each in its place in section 17.8's order
    steps = column_setup()
    steps += [{"op": "run", "label": "order-1", "study": study(4, order=1), "h_mm": 5.0,
               "refused": {"code": "CAD_STRUCTURE", "params": {"reason": "buckling_order", "element_order": 1}}},
              {"op": "run", "label": "order-absent", "study": study(4, order=None), "h_mm": 5.0,
               "refused": {"code": "CAD_STRUCTURE", "params_subset": {"reason": "buckling_order"}}}]
    steps += [{"op": "start", "fixture": "column"}, material("body3", STEEL), cond("fixed", [face("start")]),
              cond("pressure", [face("end")], pa=-1e6),
              {"op": "run", "label": "pulled", "study": study(4), "h_mm": 5.0,
               "refused": {"code": "CAD_STRUCTURE", "params_keys": ["reason", "limit"],
                           "params_subset": {"reason": "buckling_none"}}}]
    steps += [{"op": "start", "fixture": "column"}, material("body3", STEEL), cond("fixed", [face("start")]),
              {"op": "run", "label": "no-load", "study": study(4), "h_mm": 5.0,
               "refused": {"code": "CAD_STRUCTURE", "params_subset": {"reason": "buckling_no_load"}}}]
    steps += [{"op": "start", "fixture": "column"}, material("body3", STEEL), cond("fixed", [face("start")]),
              cond("displacement", [face("end")], dz=-1e-3),
              {"op": "run", "label": "displacement", "study": study(4), "h_mm": 5.0,
               "refused": {"code": "CAD_STRUCTURE", "params": {"reason": "buckling_displacement",
                                                               "conditions": ["bc92"]}}}]
    steps += [{"op": "start", "fixture": "on_block"}, material("body3", STEEL), material("body8", STEEL),
              {"op": "set_interface", "bodies": ["body8", "body3"], "state": "contact"},
              cond("fixed", [face("start")]), cond("pressure", [face("end", *q)], pa=1e6),
              {"op": "run", "label": "contact", "study": study(4), "h_mm": 5.0,
               "refused": {"code": "CAD_STRUCTURE", "params_subset": {"reason": "contact_kind"}}}]
    cases.append({"id": "BU10", "status": "registered", "steps": steps,
                  "title": "Refused with a reason: order 1 or no order, loads that only pull, no load, a displacement "
                           "other than 0, a contact pair"})

    # BU11: the reader's refusals of keys this kind does not take, and of count
    steps = column_setup()
    for key, value, code, path in (("element_shape", "curved", "CAD_SCHEMA", "element_shape"),
                                   ("reference_kelvin", 300.0, "CAD_SCHEMA", "reference_kelvin"),
                                   ("count", 0, "CAD_RANGE", "count"), ("count", 41, "CAD_RANGE", "count")):
        s = study(4)
        s[key] = value
        steps.append({"op": "run", "label": f"{key}-{value}", "study": s, "h_mm": 5.0,
                      "refused": {"code": code, "path_end": path}})
    s = study(4)
    del s["count"]
    steps.append({"op": "run", "label": "count-absent", "study": s, "h_mm": 5.0,
                  "refused": {"code": "CAD_SCHEMA", "path_end": "count"}})
    cases.append({"id": "BU11", "status": "registered", "steps": steps,
                  "title": "The reader: keys this kind does not take, and count absent or out of range"})
    for c in cases:
        c["expect_text"] = TEXT[c["id"]]
    return cases


TEXT = {
    "BU1": (
        "A steel column 10 x 10 mm, 200 mm long, held on its base face (fixed) and pressed by 1 MPa on its top; a "
        "buckling study, count 4, order 2, at h 5 and 2.5 mm, each beside a structural study of the same document at "
        "order 2. The first two factors against Euler's fixed-free load with Timoshenko's shear correction (Cowper's "
        "coefficient of a rectangle), 102.647 at 1 MPa, within twice the independent solve's own difference from it on "
        "the run's mesh, at least 0.1 % and at most 1 %; the two factors, the column's two directions, apart by at most "
        "twice the independent solve's own split on the run's mesh, at least 2e-4 and at most 1e-3; each factor within 1e-6 of the independent solve on the record's own mesh and the spaces of the "
        "shapes of factors 1 and 2 and of 3 and 4 within 1e-4 rad of its; values.prestress the structural record's "
        "values within 1e-9 of each value's scale; each body's stress_at_factor_1_pa its max_von_mises_pa times the "
        "first factor and each entry's stress_at_factor_pa the largest of the bodies' stresses at that factor, within "
        "1e-12."),
    "BU2": (
        "A steel plate 2 mm thick (x), 20 mm wide (y) and 100 mm long (z), held on its base face, its two side faces "
        "y = 0 and 20 mm held normal to themselves (symmetry), pressed by 1 MPa on its top; count 2, order 2, at h 5 "
        "and 2 mm. Held so, the plate bends in plane strain: the first factor against Euler's fixed-free load with E / "
        "(1 - nu^2) in bending and Timoshenko's shear correction (5/6), 18.0711 at 1 MPa, gated as BU1; each factor "
        "against the independent solve on the record's mesh as BU1. The independent solve on structured meshes of the "
        "plate stands 0.18 %, 0.11 % and 0.09 % above the closed form (1,920, 6,480 and 15,360 tetrahedra)."),
    "BU3": (
        "A steel tube, outer radius 10 mm, wall 1 mm, 200 mm long, revolved through 360 degrees, held on its base ring "
        "and pressed by 1 MPa on its top ring; count 4, order 2, at h 5 and 2 mm. Its mesh has straight edges (section "
        "17.4), so the closed form is taken on the section that mesh has: the area and the second moment of area about "
        "each axis across the tube measured from the record's tetrahedra (the volume and its second moments over the "
        "length), the smaller moment, Euler's fixed-free load with Timoshenko's shear correction (Cowper's coefficient "
        "of a thin tube). The first two factors against it, gated as BU1; the two apart as BU1; against "
        "the independent solve on the record's mesh as BU1."),
    "BU4": (
        "The column as two halves bonded in series: steel from z = 0 to 100 mm (body3), aluminium (70 GPa, 0.33) from "
        "100 to 200 mm (body8), held at the foot, 1 MPa on the top; count 4, order 2, at h 5 and 2.5 mm. The first two "
        "factors against the stepped column's factor of the one-dimensional Euler-Bernoulli column (74.816 at 1 MPa), "
        "gated as BU1 (the independent solve's own difference includes the shear and the 3D foot that the "
        "one-dimensional column leaves out); the two apart as BU1; against the independent solve as BU1."),
    "BU5": (
        "The steel column standing under its weight alone, acceleration_m_s2 (0, 0, -10000) so that the weight "
        "matters, held at its foot; count 4, order 2, at h 5 mm: the first two factors against Greenhill's standing "
        "column, q L^3 = 7.837347 E I (20.7998), gated as BU1. Then with 50 MPa on its top as well, every load growing "
        "with the factor (section 17.1): against the one-dimensional column under its weight and the top load "
        "(1.87977), gated as BU1. Against the independent solve as BU1."),
    "BU6": (
        "Two steel columns 10 x 10 mm side by side, touching on x = 10 mm and separated, 200 mm (body3) and 150 mm "
        "(body8) long, each held at its foot and pressed by 1 MPa on its top; count 8 for both, and count 4 for each "
        "listed alone (bodies), order 2 at h 5 mm, one mesh. Separated bodies transfer nothing (section 17.5): the "
        "pair's eight factors are the two alone runs' together, each within 1e-6 (separate eigensolves); against the independent solve as "
        "BU1."),
    "BU7": (
        "A steel plate 40 x 100 x 2 mm held on its face y = 0 and pressed by 1 MPa on its face y = 100 mm, buckling "
        "out of its plane; count 4, order 2, at h 5 and 2.5 mm: each factor within 1e-6 of the independent solve on "
        "the record's mesh and each shape's space within 1e-4 rad. No closed form is used: a plate's closed forms need "
        "a loaded edge that is also held, which one condition per face does not allow."),
    "BU8": (
        "Two 10 x 10 x 200 mm columns side by side, bonded, steel (body3) and a polymer (3 GPa, 0.35; body8), both held "
        "at the foot, only the steel's top pressed by 1 MPa; count 2, order 2, at h 5 mm. The yield strengths stand far "
        "from the largest stresses at the first factor of the independent solve on the same document (steel 109.9 MPa, "
        "polymer 2.3 MPa at h 5 mm; 116.4 and 2.8 MPa at 2.5 mm). First steel 400 MPa and polymer 20 MPa: no "
        "W-BUCKLING-ABOVE-YIELD (the polymer's strength is under the steel's stress: a check that compared the part's "
        "largest stress with it would warn); then steel 50 MPa: the warning names body3 only, with stress_pa its "
        "stress_at_factor_1_pa and yield_strength_pa its material's."),
    "BU9": (
        "The column pressed by 200 MPa: its first factor is under 1 (about 0.51): the record is written with "
        "W-BUCKLING-BELOW-LOAD, params.factor the first factor; against the independent solve as BU1."),
    "BU10": (
        "Refused, with CAD_STRUCTURE and these reasons (section 17.8): element_order 1 (buckling_order, params "
        "{reason, element_order 1}) and no element_order (buckling_order); the column pulled by -1 MPa on its top "
        "(buckling_none, params {reason, limit}); no load (buckling_no_load); a displacement of -0.001 on the top "
        "instead of a pressure (buckling_displacement, params {reason, conditions [its ID]}); a column on a block in "
        "contact with it (contact_kind)."),
    "BU11": (
        "The reader refuses, at the study's key: element_shape and reference_kelvin (CAD_SCHEMA, not keys of this "
        "kind), count 0 and 41 (CAD_RANGE) and count absent (CAD_SCHEMA)."),
}


def all_fixtures():
    out = fixtures()
    out["side_by_side_200"] = L.boxes((10, 10, 200), [("body8", "XY", 10, 0, (10, 10, 200))])
    return out


def corpus():
    return {"format": "openphysics-cad-buckling-cases", "version": 1, "registered": "2027-01-02",
            "registered_against": "claude/cad26-buckling ff54121912",
            "gates": {"floor": FLOOR, "cap": CAP, "pair": PAIR, "pair_cap": PAIR_CAP, "same": SAME, "angle_rad": ANGLE},
            "closed_forms": {k: v for k, v in CF.items()}, "yield": copy.deepcopy(YIELD),
            "fixtures": all_fixtures(), "cases": build()}


def main():
    text = json.dumps(corpus(), indent=1, ensure_ascii=False) + "\n"
    if "--check" in sys.argv:
        sys.exit(0 if OUT.exists() and OUT.read_text(encoding="utf-8") == text else 1)
    OUT.write_text(text, encoding="utf-8")


if __name__ == "__main__":
    main()
