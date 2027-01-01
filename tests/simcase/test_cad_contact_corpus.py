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
    assert [c["id"] for c in CORPUS["cases"]] == [f"CT{i}" for i in range(1, 16)]
    assert "bf847f0e00" in CORPUS["registered_against"]
    for c in CORPUS["cases"]:
        assert c["status"] == "registered" and "runner" not in c, c["id"]
        assert set(c["criteria"]) <= {int(k) for k in CORPUS["criteria"]}, c["id"]
        assert {s["op"] for s in c["steps"]} <= set(CORPUS["steps"]), c["id"]
        start = c.get("start")
        if start and not start.startswith("step:"):
            assert start in CORPUS["fixtures"], c["id"]
        for s in c["steps"]:
            if s["op"] == "start":
                assert s["fixture"] in CORPUS["fixtures"]
            for key in ("tol",):
                if key in s:
                    assert set(s[key]) <= set(CORPUS["tolerances"]), (c["id"], s)
    assert CASES["CT9"]["steps"] == [] and "pending" in CASES["CT9"]      # waits for the user (section 11.14)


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
    assert outside["params"]["reason"] == "contact_lifts"


def test_refusals_name_the_contracts_codes():
    codes = {(s["code"], (s.get("params") or {}).get("reason"), s.get("path"))
             for c in ("CT7", "CT8", "CT12", "CT15") for s in CASES[c]["steps"] if s["op"] == "refused"}
    assert codes == {("CAD_STRUCTURE_ANCHOR", "contact_free", None), ("CAD_STRUCTURE", "contact_lifts", None),
                     ("CAD_SCHEMA", None, "/interfaces/0/state"), ("CAD_STRUCTURE", "contact_kind", None),
                     ("CAD_STRUCTURE", "contact_memory", None)}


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
