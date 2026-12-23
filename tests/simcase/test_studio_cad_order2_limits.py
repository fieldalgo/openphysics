# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Size and memory at ``element_order`` 2 (cad_document_v16.md section 15.6): the unknowns' limit before and
after meshing, the order 2 memory model against the runs it was fitted to
(data/cad_memory_calibration_p2.json), and the estimate route's order 2 counts. Order 1 is unchanged: its
kinds, slopes and refusals are those of version 12.
"""
import copy
import json
import math
from pathlib import Path

import numpy as np
import pytest
import cad_worker

from simcase.studio import cad_heat, cad_limits, cad_mesh, cad_study

DATA = json.loads((Path(__file__).parent / "data" / "cad_memory_calibration_p2.json").read_text())
RUNS = [r for r in DATA["runs"] if r["order"] == 2]
FIXTURES = json.loads((Path(__file__).parent / "data" / "cad_physics_fixtures.json").read_text())


def test_an_order_2_study_has_its_own_kinds_and_order_1_keeps_version_12s():
    assert cad_limits.solve_kinds({"kind": "structural", "element_order": 2}) == ["structural_p2"]
    assert cad_limits.solve_kinds({"kind": "thermo_structural", "element_order": 2}) == ["steady_heat_p2", "structural_p2"]
    assert cad_limits.solve_kinds({"kind": "structural", "element_order": 1}) == ["structural"]
    assert cad_limits.solve_kinds({"kind": "thermo_structural"}) == ["steady_heat", "structural"]
    assert not cad_limits.second_order(["steady_heat", "structural"])
    assert set(cad_limits.SLOPES) == {"steady_heat", "transient_heat", "electric", "structural"}


def test_the_unknowns_before_meshing_are_three_times_vertices_and_edges():
    tetrahedra, nodes = cad_limits.before_meshing(10_000)
    assert cad_limits.unknowns_before_meshing(tetrahedra, nodes) == pytest.approx(3 * (2 * nodes + tetrahedra))
    # the largest estimate an order 2 run accepts: 3 (2 x 0.35 + 1) x 1.86 e <= 820 000
    largest = cad_limits.MAXIMUM_UNKNOWNS_P2 / (3 * 1.7 * cad_limits.ESTIMATE_FACTOR)
    assert cad_limits.before_meshing_refusal(largest * (1 - 1e-9), ["structural_p2"]) is None
    refused = cad_limits.before_meshing_refusal(largest * (1 + 1e-9), ["structural_p2"])
    assert (refused["code"], refused["params"]["reason"], refused["params"]["limit"],
            refused["params"]["element_order"]) == ("CAD_MESH_LIMIT", "unknowns", 820_000, 2)
    assert refused["params"]["estimate"] == math.ceil(3 * 1.7 * cad_limits.ESTIMATE_FACTOR * largest * (1 + 1e-9))
    assert cad_limits.before_meshing_refusal(largest * 2, ["structural"]) is None


def test_the_counted_unknowns_after_meshing():
    assert cad_limits.after_meshing_refusal(["structural_p2"], 1000, 100_000, edges=173_333) is None
    refused = cad_limits.after_meshing_refusal(["structural_p2"], 1000, 100_000, edges=173_334)
    assert refused["code"] == "CAD_RESULT_LIMIT" and refused["params"] == dict(
        reason="unknowns", values=820_002, limit=820_000, element_order=2)
    assert cad_limits.after_meshing_refusal(["structural"], 1000, 100_000, edges=10**7) is None


def test_edge_count_counts_each_shared_edge_once():
    two = np.array([[0, 1, 2, 3], [1, 2, 3, 4]])
    assert cad_mesh.edge_count(two) == 9


def test_the_calibration_covers_each_order_2_kind_and_fixture():
    assert {r["fixture"] for r in RUNS} == {"plate", "cylinder", "stacked_bond", "beam", "bimetal"}
    assert {r["solve"] for r in RUNS} == set(cad_limits.SLOPES_P2)
    assert all(not r.get("failed") for r in DATA["runs"])


@pytest.mark.parametrize("run", RUNS, ids=lambda r: f"{r['fixture']}-{r['h']}-{r['kind']}")
def test_every_order_2_run_is_at_or_below_its_model(run):
    kinds = ["steady_heat_p2", "structural_p2"] if run["kind"] == "thermo" else ["structural_p2"]
    model = cad_limits.memory_mb(kinds, run["tetrahedra"], run["nodes"])
    assert run["peak_children_mb"] <= model + 1e-9, (run, model)
    assert run["seconds"] <= cad_limits.time_s(kinds, run["tetrahedra"]) + 1e-9, run


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture
def native():
    if not cad_worker.worker_path():
        pytest.skip("Pinned CAD worker required")


def test_the_estimate_route_refuses_order_2_where_order_1_is_accepted(native, monkeypatch):
    from simcase.studio import cad_replay
    real = cad_replay.replay

    def replay(doc, *args, **kwargs):              # the worker's reader of the key comes with section 15.7
        if isinstance(doc, dict) and doc.get("studies"):
            doc = dict(doc, studies=[{k: v for k, v in s.items() if k != "element_order"} for s in doc["studies"]])
        return real(doc, *args, **kwargs)
    monkeypatch.setattr(cad_replay, "replay", replay)
    doc, refusal = cad_heat.upgrade_to_v6(copy.deepcopy(FIXTURES["plate"]))
    assert refusal is None
    face = "body3/extrude2/sketch1/{}"
    material = dict(id="mat90", name="Steel", thermal_conductivity=50.0, density=7800.0, specific_heat=460.0,
                    young_modulus=2e11, poisson_ratio=0.3, thermal_expansion=1.2e-5)
    conditions = [dict(id="bc1", kind="fixed", faces=[face.format("start")], unresolved=[]),
                  dict(id="bc2", kind="force", fx=0, fy=0, fz=-100.0, faces=[face.format("end")], unresolved=[])]

    def estimate(h, order):
        study = dict(id="study99", name="S", kind="structural", **({"element_order": order} if order else {}))
        d = dict(doc, version=11, materials=[material], bodies=[dict(body="body3", material="mat90")], interfaces=[],
                 conditions=conditions, studies=[study])
        return cad_study.estimate(d, "study99", h, None)
    coarse = estimate(2.0, 2)
    assert coarse["ok"] and coarse["element_order"] == 2 and coarse["limits"]["unknowns"] == 820_000
    # the counts are rounded up each, the unknowns from the unrounded ones
    assert 0 <= 3 * (2 * coarse["nodes"] + coarse["tetrahedra"]) - coarse["unknowns"] < 9
    assert coarse["quadratic_nodes"] - (coarse["nodes"] + coarse["tetrahedra"]) in (-1, 0)
    assert "element_order" not in estimate(2.0, None) and "unknowns" not in estimate(2.0, None)["limits"]
    # the plate (1000 mm³): its estimate 6300 / h³ gives 9.486 x that unknowns at order 2, over 820 000 below
    # h = 0.4178 mm, where order 1 (3 N = 1.953 x the estimate) is still accepted
    h = 0.41
    refused = estimate(h, 2)
    assert (refused["code"], refused["params"]["reason"], refused["params"]["element_order"]) == (
        "CAD_MESH_LIMIT", "unknowns", 2)
    assert estimate(h, None)["ok"] and estimate(h, 1)["ok"]


def test_an_iteration_not_accepted_above_the_factored_bound_has_its_own_reason():
    from simcase.studio import cad_structure_p2
    # galerkin's words for it, as an order 2 cantilever of 87,138 unknowns gave them
    exc = ValueError("the elastic system of 85,983 unknowns was not solved: the iteration was not accepted (its cap, "
                     "its correction test or a check of the solve), and direct_fallback is off, so nothing was factored")
    refused = cad_structure_p2.unsolved_refusal(exc, 87_138)
    assert refused["code"] == "CAD_STRUCTURE" and refused["params"] == dict(
        reason="unsolved", unknowns=87_138, factored_limit=76_000, element_order=2)
    assert "larger mesh size or element order 1" in refused["refused"]
    assert cad_structure_p2.unsolved_refusal(ValueError("the supports leave 1 rigid motion free"), 10) is None
