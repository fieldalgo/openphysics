# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The stage 6b corpus (cad_structure_cases.json) is well formed, and every registered value, bound and
converged target follows from the closed forms (cad_structure_oracle.py) and the quadratic reference
(cad_structure_values.py) as its text states."""
import json
import math
import re
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
import cad_structure_oracle as O  # noqa: E402
import cad_structure_values as V  # noqa: E402

CORPUS = json.loads((HERE / "cad_structure_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
OPS = set(CORPUS["steps"])
QUANTITIES = set(CORPUS["quantities"])
STRUCTURAL = {"fixed", "displacement", "symmetry", "pressure", "force"}
THERMAL = {"fixed_temperature"}


def items(case):
    for step in case["steps"]:
        for it in step.get("expect", []):
            yield step, it


def test_ids_statuses_and_criteria():
    ids = [c["id"] for c in CORPUS["cases"]]
    assert len(ids) == len(set(ids)) == 22
    for c in CORPUS["cases"]:
        assert c["status"] in ("registered", "wired")
        assert c["start"] in CORPUS["fixtures"]
        assert c["criteria"] and all(str(k) in CORPUS["criteria"] for k in c["criteria"])
        assert c["expect_text"] and c["title"]


@pytest.mark.parametrize("cid", sorted(CASES))
def test_steps_and_quantities_are_named(cid):
    case = CASES[cid]
    for step in case["steps"]:
        assert step["op"] in OPS, step["op"]
        if step["op"] == "set_condition":
            assert step["kind"] in STRUCTURAL | THERMAL
            assert all(re.fullmatch(r"body\d+/[a-z]+\d+/sketch\d+/(start|end|side/[a-z-]+)", f) for f in step["faces"])
        if step["op"] == "converge":
            assert step["quantity"]["quantity"] in QUANTITIES
    for _, it in items(case):
        assert it["quantity"] in QUANTITIES, it["quantity"]


def test_faces_belong_to_their_fixture():
    for c in CORPUS["cases"]:
        fixture = json.dumps(CORPUS["fixtures"][c["start"]])
        for step in c["steps"]:
            for face in step.get("faces", []):
                body, feature, sketch = face.split("/")[:3]
                assert f'"{feature}"' in fixture and f'"{sketch}"' in fixture and f'"{body}"' in fixture, face


def test_materials_and_supports_of_each_run():
    """Every solved case sets a complete material on each body it loads (the refusal cases leave one property
    out on purpose) and holds every structural group."""
    for c in CORPUS["cases"]:
        mats = [s for s in c["steps"] if s["op"] == "set_material"]
        if c["id"] in ("RF5", "RF6"):
            missing = {"RF5": "young_modulus", "RF6": "thermal_expansion"}[c["id"]]
            assert all(missing not in m for m in mats)
            continue
        if c["id"] == "IV2":
            continue
        assert mats and all(all(k in m for k in CORPUS["materials"]) for m in mats)


@pytest.mark.parametrize("cid", sorted(CASES))
def test_registered_values_follow_from_the_oracle(cid):
    for _, it in items(CASES[cid]):
        if "formula" in it and "value" in it:
            assert math.isclose(O.evaluate(it["formula"], it["params"]) * 1e3, it["value"], rel_tol=1e-12)


def test_exact_case_values():
    el1 = CASES["EL1"]["steps"][-1]["expect"]
    p = el1[0]["params"]
    assert math.isclose(O.bar_extension(p), 2e-5, rel_tol=1e-12)
    assert el1[2]["value"] == [O.bar_stress(p), 0.0, 0.0]
    te2 = CASES["TE2"]["steps"][-1]["expect"]
    assert math.isclose(te2[1]["value"][2], -240e6, rel_tol=1e-12)
    assert math.isclose(te2[2]["value"][0], -12e3, rel_tol=1e-12)
    te3 = CASES["TE3"]["steps"][-1]["expect"][0]
    assert math.isclose(te3["value"], 0.012, rel_tol=1e-12)
    rs1 = CASES["RS1"]["steps"]
    assert rs1[-1]["expect"][-1]["value"] == 2 * rs1[-3]["expect"][0]["value"]


def test_patch_loads_are_the_stress_on_each_face():
    case = CASES["EL2"]
    p = case["steps"][-1]["expect"][0]["params"]
    faces = {"side/right": ([1, 0, 0], 50e-6), "side/bottom": ([0, -1, 0], 100e-6), "side/top": ([0, 1, 0], 100e-6),
             "end": ([0, 0, 1], 200e-6)}
    forces = [s for s in case["steps"] if s["op"] == "set_condition" and s["kind"] == "force"]
    assert len(forces) == 4
    for s in forces:
        normal, area = faces[s["faces"][0].split("sketch1/")[1]]
        for axis, key in zip("xyz", ("fx", "fy", "fz")):
            assert math.isclose(s[key], O.patch_traction_force(dict(p, A=area, normal=normal, axis=axis)),
                                rel_tol=1e-12, abs_tol=1e-9)


@pytest.mark.parametrize("cid", sorted(c for c in CASES if any(s["op"] == "converge" for s in CASES[c]["steps"])))
def test_convergence_bounds_follow_from_their_predictions(cid):
    for step in CASES[cid]["steps"]:
        if step["op"] != "converge":
            continue
        pred = step["predicted"]
        scale = abs(step.get("relative_to", step.get("target")))
        target = step.get("target")
        values = pred["values"]
        errors = [abs(v) / scale for v in values] if target is None else [abs(v - target) / scale for v in values]
        assert [round(e, 6) for e in errors] == pred["errors_rel"]
        assert errors[0] > errors[1] > errors[2]
        if step["order_from"] == "error":
            order = math.log2(errors[1] / errors[2])
        else:
            order = math.log2(abs(values[0] - values[1]) / abs(values[1] - values[2]))
        assert round(order, 3) == pred["order"] and order >= step["order_min"] == 1.5
        assert step["finest_error_rel_max"] >= 2 * errors[2] - 1e-6
        assert step["finest_error_rel_max"] <= 2 * errors[2] + 2e-3  # only the target's uncertainty is added


def test_lame_targets():
    for cid, nu in (("EL5", 0.3), ("EL6", 0.49)):
        step = [s for s in CASES[cid]["steps"] if s["op"] == "converge"][0]
        want = O.lame_radial_displacement({"P": 1e8, "a": 0.01, "b": 0.015, "E": 2e11, "nu": nu, "r": 0.01}) * 1e3
        assert math.isclose(step["target"], want, rel_tol=1e-12)
    # locking: at nu = 0.49 the predicted mean errors are four to seven times those at nu = 0.3
    e5 = [s for s in CASES["EL5"]["steps"] if s["op"] == "converge"][0]["predicted"]["errors_rel"]
    e6 = [s for s in CASES["EL6"]["steps"] if s["op"] == "converge"][0]["predicted"]["errors_rel"]
    assert all(3.5 < b / a < 7.5 for a, b in zip(e5, e6))


def test_converged_values_recompute():
    """The quadratic targets: the coarse levels recompute, and the extrapolation of the registered levels
    gives the registered limit and order."""
    stored = CORPUS["converged_values"]
    for name, fn in (("cantilever", V.cantilever), ("bimetal", V.bimetal)):
        s = stored[name]
        for n, value in list(zip(s["levels"], s["values"]))[:2]:
            assert math.isclose(fn(n), value, rel_tol=1e-9), (name, n)
        limit, order = V.extrapolate(s["levels"], s["values"])
        assert math.isclose(limit, s["limit"], rel_tol=1e-12) and math.isclose(order, s["order"], rel_tol=1e-9)
    el3 = [st for st in CASES["EL3"]["steps"] if st["op"] == "converge"][0]
    te4 = [st for st in CASES["TE4"]["steps"] if st["op"] == "converge"][0]
    assert math.isclose(el3["target"], stored["cantilever"]["limit"] * 1e3, rel_tol=1e-12)
    assert math.isclose(te4["target"], stored["bimetal"]["limit"] * 1e3, rel_tol=1e-12)


def test_slab_case():
    import cad_physics_oracle as P
    q = P.evaluate("slab_stored_heat", {"rho_c": 1e6, "A": 2e-4, "L": 0.005, "T0": 300.0, "T1": 400.0, "k": 10.0,
                                        "t": 1.25})
    want = O.slab_end_displacement({"alpha": 1.2e-5, "nu": 0.3, "Q": q, "rho_c": 1e6, "A": 2e-4}) * 1e3
    for step in CASES["TE5"]["steps"]:
        if step["op"] == "run":
            assert step["study"]["heat"] == step["also_studies"][0]["id"]
            item = [it for it in step["expect"] if it["quantity"] == "face_mean_displacement_mm"][0]
            assert math.isclose(item["value"], want, rel_tol=1e-12)


def test_refusals_name_contract_codes():
    codes = {"CAD_STRUCTURE_ANCHOR", "CAD_CONDITION_SYMMETRY", "CAD_MATERIAL_PROPERTY", "CAD_CONDITION_CONFLICT"}
    for c in CORPUS["cases"]:
        for step in c["steps"]:
            if step["op"] == "refused":
                assert step["code"] in codes
                assert step["params"]
    free = [s for s in CASES["RF2"]["steps"] if s["op"] == "refused"][0]["params"]["free"]
    assert [m["kind"] for m in free] == ["translation", "translation", "rotation"]


def test_page_lists_every_case():
    page = (HERE.parents[1] / CORPUS["page"]).read_text(encoding="utf-8")
    ko = (HERE.parents[1] / "docs/locales/ko/pages" / CORPUS["page"].removeprefix("docs/")).read_text(encoding="utf-8")
    for c in CORPUS["cases"]:
        assert f"| {c['id']} |" in page and f"| {c['id']} |" in ko
