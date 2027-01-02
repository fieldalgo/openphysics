# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD contact corpus (cad_contact_cases.json) checked on its own: the file is what its builder
(cad_contact_values.py) writes, every closed-form value is recomputed from the oracle (cad_contact_oracle.py) and the
oracle is checked against independent computations (a linear solve of the compound cylinder's conditions, the limits
of equal materials), and the independent contact code (cad_contact_reference.py) passes the uniform states of CT1 and
CT3 exactly. No implementation of version 17 section 11 is involved; every case is registered and none is run by
anything yet."""
import json
import math
from pathlib import Path

import cad_contact_oracle as O
import cad_contact_values as V
import numpy as np
import pytest

HERE = Path(__file__).parent
CORPUS = json.loads((HERE / "cad_contact_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
STEEL, AL = V.MATERIALS["steel"], V.MATERIALS["aluminium"]


def runs(cid):
    return [s for s in CASES[cid]["steps"] if s["op"] == "run"]


def test_corpus_is_what_its_builder_writes():
    assert json.dumps(V.corpus(), indent=1, ensure_ascii=False) + "\n" == (HERE / "cad_contact_cases.json").read_text(
        encoding="utf-8")


def test_corpus_shape():
    assert CORPUS["format"] == "openphysics-cad-contact-cases"
    assert [c["id"] for c in CORPUS["cases"]] == ([f"CT{i}" for i in range(1, 9)] + ["CT9a", "CT9b"]
                                                  + [f"CT{i}" for i in range(10, 30)]
                                                  + ["CT30a", "CT30b", "CT31", "CT31b", "CT32", "CT33", "CT34",
                                                     "CT35", "CT36"])
    assert "00c4f3f793" in CORPUS["registered_against"]
    for c in CORPUS["cases"]:
        # CT1 to CT33 passed on the server; CT10 is a script (studies/), not a runner case; CT34 to CT36 were
        # registered before the fixes of what they add
        want = "registered" if c["id"] in ("CT10", "CT34", "CT35", "CT36") else "wired"
        assert c["status"] == want and "runner" not in c, c["id"]
        assert set(c["criteria"]) <= {int(k) for k in CORPUS["criteria"]}, c["id"]
        assert {s["op"] for s in c["steps"]} <= set(CORPUS["steps"]), c["id"]
        assert all("deferred" not in s or c["id"] == "CT12" for s in c["steps"]), c["id"]
        start = c.get("start")
        if start and not start.startswith("step:"):
            assert start in CORPUS["fixtures"], c["id"]
        for s in c["steps"]:
            if s["op"] == "start":
                assert s["fixture"] in CORPUS["fixtures"]
            for key in ("tol",):
                if key in s:
                    assert set(s[key]) <= set(CORPUS["tolerances"]), (c["id"], s)
    assert not any("pending" in c for c in CORPUS["cases"])


def test_other_kinds_follow_section_11_4():
    """CT9a: heat, electric and Joule records equal the bonded document's; CT9b: modes equals separated,
    thermo_structural is refused before any solve and runs with one side left out, a sweep is its single runs."""
    eq = [s for s in CASES["CT9a"]["steps"] if s["op"] == "records_equal"]
    assert [s["label"] for s in eq] == ["steady_heat", "transient_heat", "electric", "joule"]
    assert [s["study"] and s["study"]["kind"] for s in eq] == [None, "transient_heat", "electric", "joule"]
    for s in eq:
        assert [i["state"] for i in s["interfaces"]] == ["contact", "bonded"] and "mesh key included" in s["compare"]
    b = {s.get("label"): s for s in CASES["CT9b"]["steps"]}
    assert [i["state"] for i in b["modes"]["interfaces"]] == ["contact", "separated"]
    assert b["thermo"]["params"] == {"reason": "contact_kind", "pairs": ["~body3|body7"]} and b["thermo"]["when"] == "before_any_solve"
    assert b["thermo_one_side"]["study"]["bodies"] == ["body3"]
    assert [i["state"] for i in b["thermo_one_side"]["interfaces"]] == ["contact", "bonded"]
    assert b["sweep"]["sweep"]["values"] == [5e6, 1e7]


def test_uniform_stacks_are_the_closed_forms():
    """CT1: uniaxial strain, u_z = -p z / E_oed in each layer; CT3: the approach p (H1 / E1 + H2 / E2) with nu 0."""
    e_oed = STEEL["young_modulus"] * 0.7 / (1.3 * 0.4)
    assert O.oedometric_modulus(STEEL["young_modulus"], 0.3) == pytest.approx(e_oed, rel=1e-15)
    z = runs("CT1")[0]["expect"]["displacement_z_m"]["piecewise_linear_in_z"]
    assert z["z_mm"] == [0.0, 5.0, 10.0]
    assert z["value_m"] == pytest.approx([0.0, -1e7 * 0.005 / e_oed, -1e7 * 0.010 / e_oed], rel=1e-14)
    z3 = runs("CT3")[0]["expect"]["displacement_z_m"]["piecewise_linear_in_z"]["value_m"]
    assert z3 == pytest.approx([0.0, -1e7 * 0.005 / 200e9, -1e7 * (0.005 / 200e9 + 0.005 / 70e9)], rel=1e-14)
    for cid in ("CT1", "CT3", "CT11"):
        for r in runs(cid):
            (c,) = r["expect"]["contacts"].values()
            assert c["normal_force_n"]["value"] == pytest.approx(1000.0, rel=1e-14)
            assert c["pressure_pa_every_vertex"]["value"] == 1e7 and c["pressing_vertices"] == "vertices"
    slaves = {r["label"]: r["expect"]["contacts"]["~body3|body7"]["force_n"]["value"][2] for r in runs("CT1")}
    assert slaves == {"o1-lower": -1000.0, "o1-upper": 1000.0, "o2-lower": -1000.0, "o2-upper": 1000.0}


def test_imposed_top_displacement_gives_the_pressure_back():
    """CT14a: CT1's top displacement imposed gives 10 MPa back (the two closed forms agree)."""
    layers = [(0.005, STEEL["young_modulus"], 0.3)] * 2
    top = O.stack_under_pressure(layers, 1e7)[1]
    p, tops = O.stack_under_displacement(layers, top)
    assert p == pytest.approx(1e7, rel=1e-14) and tops[1] == pytest.approx(top, rel=1e-14)


def test_sliding_cantilevers_are_beam_theory():
    """CT4: each beam takes half the moment; the bonded pair has I of 8 beams, a quarter of the tip deflection."""
    b = O.sliding_cantilevers(0.1, 0.01, 0.005, 200e9, 10.0)
    ei = 200e9 * 0.01 * 0.005 ** 3 / 12
    assert b["tip_m"] == pytest.approx(10.0 * 0.1 ** 3 / (3 * 2 * ei), rel=1e-14)
    assert b["tip_m"] == pytest.approx(4 * b["bonded_tip_m"], rel=1e-14)
    # the slope at the tip of a beam carrying F / 2: (F / 2) L^2 / (2 E I); the faces slide by t times it
    assert b["slip_m"] == pytest.approx(0.005 * (10.0 / 2) * 0.1 ** 2 / (2 * ei), rel=1e-14)


def test_compound_cylinder_meets_a_linear_solve_of_its_conditions():
    """CT5: Lame's plane strain tube with the contact pressure as unknown, solved as a 3 x 3 linear system of its
    three conditions (sigma_rr(a) = -q, sigma_rr(b) = -p, equal radial displacements at a), and the equal-material
    limit (a solid cylinder under p: q = p)."""
    a, b, p = 0.01, 0.02, 1e7

    def lame(e, nu):
        return e * nu / ((1 + nu) * (1 - 2 * nu)), e / (2 * (1 + nu))
    l1, m1 = lame(AL["young_modulus"], AL["poisson_ratio"])
    l2, m2 = lame(STEEL["young_modulus"], STEEL["poisson_ratio"])
    system = np.array([[2 * (l2 + m2), -2 * m2 / a ** 2, 1.0], [2 * (l2 + m2), -2 * m2 / b ** 2, 0.0],
                       [a, 1 / a, a / (2 * (l1 + m1))]])
    big_a, big_c, q = np.linalg.solve(system, [0.0, -p, 0.0])
    r = O.compound_cylinder(a, b, (AL["young_modulus"], AL["poisson_ratio"]),
                            (STEEL["young_modulus"], STEEL["poisson_ratio"]), p)
    assert r["contact_pa"] == pytest.approx(q, rel=1e-12)
    assert r["u_outer_m"] == pytest.approx(big_a * b + big_c / b, rel=1e-12)
    same = O.compound_cylinder(a, b, (STEEL["young_modulus"], 0.3), (STEEL["young_modulus"], 0.3), p)
    assert same["contact_pa"] == pytest.approx(p, rel=1e-14)
    assert same["u_outer_m"] == pytest.approx(-p * b / (2 * (l2 + m2)), rel=1e-14)
    runs5 = runs("CT5")
    assert [x["expect"]["contact_pressure_pa"]["value"] for x in runs5] == [r["contact_pa"]] * 2
    assert runs5[0]["expect"]["contacts"]["~body3|body6"]["paired_area_mm2"]["value"] == pytest.approx(
        math.pi * 10 * 10 / 2, rel=1e-15)


def test_statics_of_the_tipping_block():
    """CT15: inside the base the contact's force is the load, centred at e; outside there is no equilibrium."""
    assert O.tipping_resultant(1000.0, 0.006, 0.01) == (1000.0, 0.006)
    assert O.tipping_resultant(1000.0, 0.012, 0.01) is None
    (inside,) = runs("CT15")
    assert inside["expect"]["centre_of_pressure_x_mm"]["value"] == 20.0 + 6.0
    (outside,) = [s for s in CASES["CT15"]["steps"] if s["op"] == "refused"]
    assert outside["params"]["reason"] == "contact_lifts" and outside["when"] == "before_solve"
    assert outside["params"]["free"] == [{"moves": [{"bodies": ["body7"], "motion": "certificate"}]}]


def _holding_refusals():
    return [(c["id"], s) for c in CORPUS["cases"] for s in c["steps"]
            if s["op"] == "refused" and (s.get("params") or {}).get("reason") in
            ("contact_free", "contact_lifts", "contact_unfixed")]


def test_holding_refusals_have_the_final_form():
    """Section 11.6: free is a list of {moves: [{bodies, motion}]}; bodies lists every body that moves, in body
    order; contact_lifts and contact_unfixed carry one_way, contact_free does not; lifts and free are decided before
    the solve, unfixed after it."""
    found = set()
    for cid, s in _holding_refusals():
        p = s["params"]
        found.add((cid, p["reason"]))
        assert set(p) == ({"reason", "bodies", "free"} | ({"one_way"} if p["reason"] != "contact_free" else set()))
        moved = []
        for entry in p["free"]:
            assert list(entry) == ["moves"] and entry["moves"], cid
            for g in entry["moves"]:
                assert list(g) == ["bodies", "motion"], cid
                moved += g["bodies"]
        assert p["bodies"] == sorted(set(moved), key=lambda b: int(b.removeprefix("body"))), cid
        assert s["when"] == ("after_solve" if p["reason"] == "contact_unfixed" else "before_solve"), cid
        if p["reason"] != "contact_free":
            assert p["one_way"] is True, cid
    assert found == {("CT5", "contact_free"), ("CT7", "contact_free"), ("CT8", "contact_lifts"),
                     ("CT15", "contact_lifts"), ("CT16", "contact_free"), ("CT17", "contact_unfixed"),
                     ("CT17", "contact_lifts")}
    (two,) = [s for cid, s in _holding_refusals() if cid == "CT16"]
    assert two["params"]["free"] == [{"moves": [
        {"bodies": ["body3"], "motion": {"kind": "translation", "axis": "z"}},
        {"bodies": ["body7"], "motion": {"kind": "translation", "axis": "z"}}]}]
    lifted = [(cid, s) for cid, s in _holding_refusals() if s["params"]["reason"] == "contact_lifts"]
    assert [cid for cid, _ in lifted] == ["CT8", "CT15", "CT17"]
    for cid, s in lifted:        # the balance's certificate is checked by its properties, not its axis
        assert s["params"]["free"][0]["moves"][0]["motion"] == "certificate", cid
        assert set(s["certificate"]) == {"motion", "moves_only", "load_work", "closes_no_vertex", "moves_no_support"}
    (pin,) = [s for cid, s in _holding_refusals() if cid == "CT5"]
    assert pin["params"]["free"][0]["moves"][0]["motion"]["point_mm"] == [0.0, "not gated", 0.0]


def test_contact_faces_are_checked_against_the_record():
    """CT1, CT6 (order 1) and CT11: the map of the contact against the record's own values within 1e-5."""
    got = {(cid, r["label"]) for cid in ("CT1", "CT6", "CT11") for r in runs(cid) if "contact_faces" in r["expect"]}
    assert got == {("CT1", "o1-lower"), ("CT1", "o1-upper"), ("CT1", "o2-lower"), ("CT1", "o2-upper"), ("CT6", "o1"),
                   ("CT11", "o1"), ("CT11", "o2")}
    for cid, label in got:
        (f,) = next(r for r in runs(cid) if r["label"] == label)["expect"]["contact_faces"].values()
        assert {k: (v["equals"], v["tol"]["rel"]) for k, v in f.items()} == {
            "pressure_integral_n": ("normal_force_n", 1e-5), "area_mm2": ("paired_area_mm2", 1e-5),
            "max_pressure_pa": ("contact_pressure_max", 1e-5)}


def test_stacks_held_through_each_other_carry_the_load():
    """CT16: each of the three contacts carries the 1000 N on the top; CT17: the floor carries the 1000 N down and
    the wall the 100 N toward it."""
    for r in runs("CT16"):
        assert len(r["interfaces"]) == 3
        forces = {t: c["normal_force_n"]["value"] for t, c in r["expect"]["contacts"].items()}
        assert forces == {"~body3|body8": 1000.0, "~body8|body12": 1000.0, "~body12|body16": 1000.0}
    got = {r["label"]: r["expect"]["contacts"] for r in runs("CT17")}
    assert got["two_walls"]["~body3|body12"]["force_n"]["value"] == [0.0, 0.0, 1000.0]
    assert got["toward"]["~body8|body12"]["force_n"]["value"] == [100.0, 0.0, 0.0]


def test_refusals_name_the_contracts_codes():
    codes = {(s["code"], (s.get("params") or {}).get("reason", s.get("params_reason")), s.get("path"))
             for c in CASES for s in CASES[c]["steps"] if s["op"] == "refused"}
    assert codes == {("CAD_STRUCTURE_ANCHOR", "contact_free", None), ("CAD_STRUCTURE", "contact_lifts", None),
                     ("CAD_STRUCTURE", "contact_unfixed", None), ("CAD_SCHEMA", None, "/interfaces/0/state"),
                     ("CAD_STRUCTURE", "contact_kind", None), ("CAD_STRUCTURE", "contact_memory", None),
                     ("CAD_STRUCTURE", "contact_time", None), ("CAD_STRUCTURE", "contact_same_group", None),
                     ("CAD_STRUCTURE_ANCHOR", "none", None),
                     ("CAD_STRUCTURE", "contact_shared_edge", None)}


def test_fixtures_have_the_stated_measures():
    def rects(doc):
        out = []
        for c in doc["commands"]:
            if c["op"] == "sketch":
                k = {x["id"].split("-", 1)[-1]: x.get("value") for x in c["constraints"]}
                out.append([k.get("width", k.get("thickness")), k.get("height")])
            if c["op"] in ("extrude", "revolve"):
                out[-1].append(c.get("depth", c.get("angle")))
        return out
    f = CORPUS["fixtures"]
    assert rects(f["stack"]) == [[10, 10, 5], [10, 10, 5]]
    assert rects(f["beams"]) == [[100, 10, 5], [100, 10, 5]]
    assert rects(f["block_on_plate"]) == [[30, 30, 5], [10, 10, 10]]
    assert rects(f["tee_e6"]) == [[40, 20, 5], [20, 10, 10], [40, 10, 5], [4, 4, 2]]
    assert rects(f["core_in_tube"]) == [[10, 10, 90], [10, 10, 90]]
    assert rects(f["three_stack"]) == [[10, 10, 5]] * 4
    assert rects(f["walls"]) == [[30, 10, 5], [5, 10, 10], [20, 10, 10], [5, 10, 10]]
    assert rects(f["one_wall"]) == rects(f["walls"])[:3]
    assert list(f["block"]) == ["next_id", "files", "workplanes", "commands"] and rects(f["block"]) == [[10, 10, 5]]


def _stack_problem(order, young, poisson):
    import cad_contact_reference as R
    lo = R.box_mesh(np.linspace(0, .01, 5), np.linspace(0, .01, 5), np.linspace(0, .005, 3))
    hi = R.box_mesh(np.linspace(0, .01, 5), np.linspace(0, .01, 5), np.linspace(.005, .01, 3))
    nodes, tets, body = R.merge([lo, hi])
    P = R.Problem(nodes, tets, body, young, poisson, order)
    tol = 1e-9
    for k in (0, 1):
        for axis in (0, 1):
            P.fix(k, lambda x, a=axis: np.abs(x[a]) < tol, [axis])
            P.fix(k, lambda x, a=axis: np.abs(x[a] - .01) < tol, [axis])
    P.fix(0, lambda x: np.abs(x[2]) < tol, [0, 1, 2])
    P.pressure(1, lambda x: np.abs(x[2] - .01) < tol, 1e7)
    P.contact(0, 1, lambda x: np.abs(x[2] - .005) < tol)
    return P, R.solve(P)


@pytest.mark.parametrize("order", [1, 2])
def test_reference_code_passes_the_uniform_stacks(order):
    """The independent code on structured meshes: CT1's uniform state and CT3's approach at both orders, the pressure
    10 MPa at every slave vertex, every vertex pressing and the normal force 1000 N, all within 1e-10 (the weighted
    gap reproduces the consistent load of a uniform traction exactly, section 11.5)."""
    from crosscheck import require_tool
    require_tool("scikit-fem")
    P, r = _stack_problem(order, [200e9, 200e9], [0.3, 0.3])
    uz = r["u"][P.basis.nodal_dofs[2]]
    expected = -1e7 * P.mesh.p[2] / O.oedometric_modulus(200e9, 0.3)
    assert np.max(np.abs(uz - expected)) <= 1e-10 * np.max(np.abs(expected))
    assert r["pressure"] == pytest.approx(np.full(len(r["pressure"]), 1e7), rel=1e-10)
    assert r["active"].all() and r["normal_force"][0] == pytest.approx(1000.0, rel=1e-10)
    P, r = _stack_problem(order, [200e9, 70e9], [0.0, 0.0])
    top = P.basis.nodal_dofs[2][np.abs(P.mesh.p[2] - .01) < 1e-9]
    assert r["u"][top] == pytest.approx(-1e7 * (0.005 / 200e9 + 0.005 / 70e9), rel=1e-10)
    assert r["pressure"] == pytest.approx(np.full(len(r["pressure"]), 1e7), rel=1e-10)


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("inner", ["lu", "amg"])
def test_reference_by_bodies_is_the_direct_solve(order, inner):
    """solve_by_bodies (each body on its own, GMRES to a relative residual of 1e-10) gives the direct solve's answer
    on CT1's stack within 1e-9, with either inner solver (the bodies' factors, or CG with AMG)."""
    from crosscheck import require_tool
    require_tool("scikit-fem")
    if inner == "amg":
        pytest.importorskip("pyamg")
    import cad_contact_reference as R
    P, r = _stack_problem(order, [200e9, 200e9], [0.3, 0.3])
    b = R.solve_by_bodies(P, inner=inner)
    assert b["residual"] <= 1e-10 and [k for k, _ in b["inner"]] == [inner, inner]
    assert np.max(np.abs(b["u"] - r["u"])) <= 1e-9 * np.max(np.abs(r["u"]))
    assert b["pressure"] == pytest.approx(r["pressure"], rel=1e-9) and (b["active"] == r["active"]).all()
