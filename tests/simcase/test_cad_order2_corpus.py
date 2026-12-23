# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The second-order corpus (cad_order2_cases.json) recomputed apart from any implementation of contract version 16
section 15: each case's base exists in the stage 6b corpus, each bound follows from 6b's registered P1 errors by the
rule the case states, and the closed forms are recomputed. Registered cases are not run here."""
import json
from pathlib import Path

import pytest

HERE = Path(__file__).parent
O2 = json.loads((HERE / "cad_order2_cases.json").read_text(encoding="utf-8"))
C = {c["id"]: c for c in O2["cases"]}
S6 = json.loads((HERE / "cad_structure_cases.json").read_text(encoding="utf-8"))
C6 = {c["id"]: c for c in S6["cases"]}


def converge(cid, label=None):
    return next(s for s in C6[cid]["steps"] if s["op"] == "converge" and (label is None or s.get("label") == label))


def test_ids_bases_and_reasons():
    assert [c["id"] for c in O2["cases"]] == [f"EO{k}" for k in range(1, 12)]
    for c in O2["cases"]:
        assert c["status"] == "registered" and c["contract"].startswith("v16 15")
        for base in c["based_on"].replace(",", " ").split():
            if base[:2] in ("EL", "TE"):
                assert base in C6, (c["id"], base)
    for cid in ("EO4", "EO5", "EO6", "EO7"):
        assert C[cid]["why"], cid          # every bound states its reason


def test_exact_cases_are_6b_closed_forms():
    e = C["EO1"]["expect"]["face_mean_displacement_mm"]["value"]
    assert e == pytest.approx(1e4 * 0.02 / (2e11 * 5e-5) * 1e3, rel=1e-15)
    el1 = next(s for s in C6["EL1"]["steps"] if s["op"] == "run")["expect"]
    assert next(x for x in el1 if x["quantity"] == "face_mean_displacement_mm")["value"] == pytest.approx(e, rel=1e-15)
    pair = C["EO7"]["expect"]["face_mean_displacement_mm"]["value"]
    assert pair == pytest.approx(1e4 * 0.040 / (2e11 * (10e-3 * 5e-3)) * 1e3, rel=1e-15)


@pytest.mark.parametrize("cid, base, divisor", [("EO4", "EL3", 5), ("EO5", "TE4", 2)])
def test_fraction_bounds_follow_the_linear_errors(cid, base, divisor):
    e, step = C[cid]["expect"], converge(base)
    assert e["target_mm"] == step["target"] and C[cid]["setup"]["h_mm"] == step["h_mm"]
    assert e["p1_error_rel_recorded"] == step["predicted"]["errors_rel"]
    assert e["p2_error_rel_max"] == [round(x / divisor, 6) for x in step["predicted"]["errors_rel"]]
    limit = S6["converged_values"]["cantilever" if base == "EL3" else "bimetal"]
    uncertainty = abs(limit["values"][-1] - limit["limit"]) / abs(limit["limit"])
    assert uncertainty == pytest.approx(e["target_uncertainty_rel"], rel=0.05)
    assert uncertainty < min(e["p2_error_rel_max"])


def test_lame_keeps_the_linear_bound_and_order():
    e, step = C["EO6"]["expect"], converge("EL5", "mean")
    assert e["p2_error_rel_max"] == step["predicted"]["errors_rel"]
    assert e["order_min"] == 0.75 * 2 and e["finest_error_rel_max"] == step["finest_error_rel_max"]


def test_refusal_order_and_limit():
    e = C["EO10"]["expect"]
    assert e["two_apply"]["params"]["reason"] == "heat_study"           # heat_study, then tables, then meshes (Q16)
    e11 = C["EO11"]
    assert "820 000" in e11["setup"]["limit"] and "provisional" in e11["setup"]["limit"]
    assert e11["expect"]["order_2_at_h_minus"]["params"]["reason"] == "unknowns"
    assert e11["registered_again"]["previous"]["expect"]["order_2"]["params"]["limit"] == 820000
    assert set(C["EO9"]["setup"]["values"].values()) == {"CAD_RANGE", "CAD_SCHEMA"}
