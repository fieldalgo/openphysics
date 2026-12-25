# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Size and memory at ``element_order`` 2 (cad_document_v16.md section 15.6): the unknowns' limit before and
after meshing, the order 2 memory model against the runs it was fitted to
(data/cad_memory_calibration_p2.json), and the estimate route's order 2 counts. Order 1 is unchanged: its
kinds, slopes and refusals are those of version 12.
"""
import base64
import copy
import io
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest
import cad_worker

from simcase.studio import cad_heat, cad_limits, cad_mesh, cad_structure_p2, cad_study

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


def test_the_unknowns_before_meshing_bound_every_measured_mesh():
    meshes = {(r["fixture"], r["h"]): r for r in RUNS}
    assert len(meshes) == 15
    for r in meshes.values():
        counted = 3 * (r["nodes"] + r["quadratic_nodes"])
        assert counted <= cad_limits.unknowns_before_meshing(r["estimate"]), r
    e = 10_000.0
    assert cad_limits.unknowns_before_meshing(e) == pytest.approx(2.5 * e + 91.81 * e ** (2 / 3))
    # the largest estimate an order 2 run accepts: 2.5 e + 91.81 e^(2/3) <= 820 000 (e about 201,696)
    lo, hi = 1.0, 1e7
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if cad_limits.unknowns_before_meshing(mid) > 820_000 else (mid, hi)
    assert 201_000 < lo < 202_000
    assert cad_limits.before_meshing_refusal(lo * (1 - 1e-9), ["structural_p2"]) is None
    refused = cad_limits.before_meshing_refusal(lo * (1 + 1e-6), ["structural_p2"])
    assert (refused["code"], refused["params"]["reason"], refused["params"]["limit"],
            refused["params"]["element_order"]) == ("CAD_MESH_LIMIT", "unknowns", 820_000, 2)
    assert refused["params"]["estimate"] == math.ceil(cad_limits.unknowns_before_meshing(lo * (1 + 1e-6)))
    # the expected tetrahedra beside the unknowns; the volume term only when the caller gives it
    assert refused["params"]["tetrahedra"] == math.ceil(lo * (1 + 1e-6)) and "volume_tetrahedra" not in refused["params"]
    given = cad_limits.before_meshing_refusal(lo * (1 + 1e-6), ["structural_p2"], volume=1234.5)
    assert given["params"] == dict(refused["params"], volume_tetrahedra=1235)
    assert cad_limits.before_meshing_refusal(lo * 2, ["structural"]) is None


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
    # the steady heat run at order 2 has its own runs (tests/simcase/data/cad_memory_heat_run_order2.json)
    assert {r["solve"] for r in RUNS} == set(cad_limits.SLOPES_P2) - {"heat_run_order2"}
    assert all(not r.get("failed") for r in DATA["runs"])


@pytest.mark.parametrize("run", RUNS, ids=lambda r: f"{r['fixture']}-{r['h']}-{r['kind']}")
def test_every_order_2_run_is_at_or_below_its_model(run, monkeypatch):
    monkeypatch.setattr(cad_structure_p2, "preconditioner", lambda: "diagonal")   # these runs' iteration, without PyAMG
    kinds = ["steady_heat_p2", "structural_p2"] if run["kind"] == "thermo" else ["structural_p2"]
    model = cad_limits.memory_mb(kinds, run["tetrahedra"], run["nodes"])
    assert run["peak_children_mb"] <= model + 1e-9, (run, model)
    assert run["seconds"] <= cad_limits.time_s(kinds, run["tetrahedra"]) + 1e-9, run


TWO_LEVEL = json.loads((Path(__file__).parent / "data" / "cad_order2_two_level.json").read_text())["runs"]


def test_every_run_of_the_two_level_cycle_is_at_or_below_its_model(monkeypatch):
    """data/cad_order2_two_level.json: the calibration again and public parts up to 162,160 tetrahedra, with PyAMG. The time
    slope is the largest measured but for the repeat that shows the machine's spread, which passes its line by 12 %."""
    monkeypatch.setattr(cad_structure_p2, "preconditioner", lambda: "amg")
    iterated = [r for r in TWO_LEVEL if not r["factorized"]]
    assert len(TWO_LEVEL) >= 50 and max(r["tetrahedra"] for r in iterated) > 160_000

    def line(r):
        return cad_limits.time_s(["steady_heat_p2", "structural_p2"] if r["kind"] == "thermo" else ["structural_p2"], r["tetrahedra"])
    for r in iterated:
        assert r["peak_mb"] <= cad_limits.BASE_MB_P2 + cad_limits.SLOPES_P2["structural_p2"] * r["tetrahedra"] / 1000 + 1e-9, r
    repeat = [r for r in TWO_LEVEL if "again" in r["model"]]
    assert all(r["seconds"] <= line(r) for r in TWO_LEVEL if r not in repeat)
    assert [1 < r["seconds"] / line(r) < 1.2 for r in repeat] == [True]
    # neither slope is looser than its rule: the largest measured, rounded up
    large = [r for r in iterated if r["tetrahedra"] > 5000]
    assert 0 <= cad_limits.SLOPES_P2["structural_p2"] - max((r["peak_mb"] - cad_limits.BASE_MB_P2) / r["tetrahedra"] * 1000
                                                          for r in large) < 1e-3
    assert 0 <= cad_limits.TIME_SLOPE_P2_AMG - max((r["seconds"] - cad_limits.TIME_BASE_S) / r["tetrahedra"] * 1000
                                                  for r in large if r not in repeat) < 1e-3


def test_no_mesh_the_unknowns_let_through_is_refused_before_meshing_for_memory(monkeypatch):
    """At the default limit: the count times 1.86 alone would refuse from about 179,500 tetrahedra counted, the unknowns' limit
    from about 201,700, and a mesh within that limit has at most 211,340 tetrahedra."""
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    most = cad_limits.MAXIMUM_UNKNOWNS_P2 / cad_limits.LEAST_UNKNOWNS_PER_TETRAHEDRON
    assert all(r["unknowns"] / r["tetrahedra"] > cad_limits.LEAST_UNKNOWNS_PER_TETRAHEDRON for r in TWO_LEVEL + ROUTE)
    line = cad_limits.BASE_MB_P2 + cad_limits.SLOPES_P2["structural_p2"] * most / 1000
    assert cad_limits.memory_mb(["structural_p2"], most, 0, unknowns=0) == pytest.approx(line) and line < 5300
    for e in (100_000, 180_000, 201_000):
        assert cad_limits.before_meshing_refusal(e, ["structural_p2"]) is None
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, "4096")              # a lower limit still refuses, by the capped line
    refused = cad_limits.before_meshing_refusal(201_000, ["structural_p2"])
    assert refused["params"] == dict(reason="memory", estimate=math.ceil(line), limit=4096)
    # order 1 has no such bound
    assert cad_limits.expected_memory_mb(["structural"], 9e5, 0) == cad_limits.memory_mb(["structural"], 9e5, 0)


def test_the_time_without_pyamg_and_at_order_1_is_as_before(monkeypatch):
    monkeypatch.setattr(cad_structure_p2, "preconditioner", lambda: "diagonal")
    assert cad_limits.time_s(["structural_p2"], 100_000) == pytest.approx(2.2 + 492.5)
    for name in ("diagonal", "amg"):
        monkeypatch.setattr(cad_structure_p2, "preconditioner", lambda name=name: name)
        assert cad_limits.time_s(["steady_heat", "structural"], 100_000) == pytest.approx(2.2 + 67.7)
    assert cad_limits.time_s(["steady_heat_p2", "structural_p2"], 100_000) == pytest.approx(2.2 + 66.5 + 380.1)


ROUTE = json.loads((Path(__file__).parent / "data" / "cad_memory_route_p2.json").read_text())["runs"]


def route_ratio(run):
    kinds = ["steady_heat_p2", "structural_p2"] if run["kind"] == "thermo_structural" else ["structural_p2"]
    return run["peak_mb"] / cad_limits.memory_mb(kinds, run["tetrahedra"], 0, unknowns=run["unknowns"])


def test_every_route_run_is_below_its_estimate_and_the_base_is_not_loose(monkeypatch):
    """data/cad_memory_route_p2.json: public parts and a multi-body chip package, straight and curved, through the
    job route. Each peak is at most 0.90 of its estimate at the default limit; the package of 1,531 tetrahedra,
    which sets BASE_MB_P2, is the closest (0.899), so the base is not looser than its rule (CI's 22 MB) asks."""
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    assert len(ROUTE) >= 30 and {r["shape"] for r in ROUTE} == {"straight", "curved"}
    ratios = {(r["model"], r["shape"]): route_ratio(r) for r in ROUTE}
    assert max(ratios.values()) <= 0.90, max(ratios.items(), key=lambda kv: kv[1])
    top = max(ratios, key=ratios.get)
    assert top[0] == "package h 2, 6 asked" and ratios[top] > 0.85, top
    assert all(route_ratio(dict(r)) <= 0.90 for r in ROUTE)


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
    # the plate at a size over none of its walls is the volume and surface terms alone
    def count(h):
        return cad_mesh.TETRAHEDRA_PER_BODY_VOLUME * volume / h ** 3 + cad_mesh.TETRAHEDRA_PER_SURFACE * area / h ** 2
    prepared, refusal = cad_mesh.prepare(doc, 2.0, None)
    assert refusal is None, refusal
    volume, area = (prepared["solid"]["bodies"][0]["measure"][k] for k in ("volume", "area"))
    assert volume == pytest.approx(1000.0)
    assert coarse["unknowns"] == math.ceil(cad_limits.unknowns_before_meshing(count(2.0)))
    assert "element_order" not in estimate(2.0, None) and "unknowns" not in estimate(2.0, None)["limits"]
    # over 820 000 unknowns at order 2 between h = 0.30 and 0.28 mm, where order 1 is still accepted
    assert cad_limits.unknowns_before_meshing(count(0.3)) < 820_000 < cad_limits.unknowns_before_meshing(count(0.28))
    assert estimate(0.3, 2)["ok"]
    refused = estimate(0.28, 2)
    assert (refused["code"], refused["params"]["reason"], refused["params"]["element_order"]) == (
        "CAD_MESH_LIMIT", "unknowns", 2)
    # the volume term of the plate at its target size, and the full estimate, never below it
    assert refused["params"]["volume_tetrahedra"] == math.ceil(cad_mesh.TETRAHEDRA_PER_BODY_VOLUME * volume / 0.28 ** 3)
    assert refused["params"]["tetrahedra"] >= refused["params"]["volume_tetrahedra"]
    assert estimate(0.28, None)["ok"] and estimate(0.28, 1)["ok"]


FACTOR = json.loads((Path(__file__).parent / "data" / "cad_factor_calibration_p2.json").read_text())


@pytest.mark.parametrize("point", FACTOR["factorizations"], ids=lambda p: f"{p['fixture']}-{p['h']}-{p['kind']}")
def test_every_measured_factorization_is_at_or_below_095_of_its_model(point):
    assert point["peak_mb"] <= 0.95 * cad_limits.factor_mb_p2(point["unknowns"]) - 0.95 * 145 + 145 + 1e-9, point


def test_the_fallback_is_allowed_where_the_factorization_fits_the_memory_limit(monkeypatch):
    from simcase.studio import cad_structure_p2
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    assert cad_structure_p2.factor_fits(87_138) and cad_structure_p2.factor_fits(113_000)
    assert not cad_structure_p2.factor_fits(114_000) and not cad_structure_p2.factor_fits(207_013)
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, "16384")
    assert cad_structure_p2.factor_fits(160_000) and not cad_structure_p2.factor_fits(170_000)


@pytest.mark.parametrize("amg", [True, False])
def test_an_iteration_not_accepted_where_factoring_does_not_fit_has_its_own_reason(monkeypatch, amg):
    import simcase
    from simcase.studio import cad_structure_p2
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    monkeypatch.setattr(simcase, "amg_available", lambda: amg)
    # galerkin's words for it, as an order 2 cantilever of 263,016 unknowns gave them
    exc = ValueError("the elastic system of 260,985 unknowns was not solved: the iteration was not accepted (its cap, "
                     "its correction test or a check of the solve), and direct_fallback is off, so nothing was factored")
    refused = cad_structure_p2.unsolved_refusal(exc, 263_016)
    need = math.ceil(cad_limits.factor_mb_p2(263_016))
    used = "amg" if amg else "diagonal"
    assert refused["code"] == "CAD_STRUCTURE" and refused["params"] == dict(
        reason="unsolved", unknowns=263_016, factor_mb=need, limit_mb=8192, preconditioner=used, element_order=2)
    assert "larger mesh size or element order 1" in refused["refused"] and f"{need:,} MB" in refused["refused"]
    assert ("installing PyAMG" in refused["refused"]) is (not amg)
    # what the user can do: fewer unknowns, and why it is not factored (over the limit; within it, it would be)
    assert "remove small features" in refused["refused"]
    assert "whose factorization fits the 8,192 MB limit is factored instead" in refused["refused"]
    assert cad_structure_p2.unsolved_refusal(ValueError("the supports leave 1 rigid motion free"), 10) is None


def bimetal_cantilever(h, element_order=2):
    cases = json.loads((Path(__file__).parent / "cad_structure_cases.json").read_text())
    doc, refusal = cad_heat.upgrade_to_v6(copy.deepcopy(cases["fixtures"]["bimetal"]))
    assert refusal is None
    material = dict(id="mat90", name="Steel", thermal_conductivity=50.0, density=7800.0, specific_heat=460.0,
                    young_modulus=2e11, poisson_ratio=0.3, thermal_expansion=1.2e-5)
    conditions = [dict(id="bc1", kind="fixed", faces=["body3/extrude2/sketch1/side/left",
                                                     "body7/extrude6/sketch5/side/r-left"], unresolved=[]),
                  dict(id="bc2", kind="force", fx=0, fy=0, fz=-100.0, faces=["body3/extrude2/sketch1/side/right"],
                       unresolved=[])]
    return dict(doc, version=16, materials=[material], interfaces=[], conditions=conditions,
                bodies=[dict(body=b, material="mat90") for b in ("body3", "body7")],
                studies=[dict(id="study99", name="S", kind="structural", element_order=element_order)])


def test_amg_solves_a_cantilever_the_diagonal_iteration_does_not_where_factoring_is_not_allowed(native, monkeypatch):
    """The bimetal cantilever at h 2 mm (18,759 unknowns): with the factorization not allowed, the diagonal
    iteration reaches its cap (2,641 iterations measured) and the solve is refused; AMG's iteration is accepted
    (436 measured) with the factored solve's displacement."""
    pytest.importorskip("pyamg")
    import simcase
    from simcase.studio import cad_structure, cad_structure_p2
    doc = bimetal_cantilever(2.0)
    checked = cad_study.check(doc, "study99", 2.0, None)
    meshed = cad_study.mesh_run(checked, Jobs())
    inputs = meshed["inputs"]
    mesh = cad_study.Mesh(meshed["volume"], inputs)
    el = cad_structure._Elastic(mesh, inputs["structure"])
    lifted = cad_structure_p2.Lifted(mesh)
    factored = cad_structure_p2.solve(lifted, el)[0].displacement
    from simcase.studio import cad_fill   # the factorization not allowed: the check says it does not fit
    monkeypatch.setattr(cad_fill, "check", lambda lifted, prescribed: dict(fits=False, factor_mb=1e9,
                                                                            method="referee"))
    monkeypatch.setattr(simcase, "amg_available", lambda: False)
    with pytest.raises(ValueError, match="direct_fallback is off"):
        cad_structure_p2.solve(lifted, el)
    monkeypatch.setattr(simcase, "amg_available", lambda: True)
    u = np.asarray(cad_structure_p2.solve(lifted, el)[0].displacement)
    assert np.abs(u - factored).max() <= 1e-8 * np.abs(factored).max()


def test_a_cantilever_whose_iteration_is_not_accepted_is_factored_where_it_fits(native, monkeypatch):
    """The bimetal strip held on its left faces at h 1 mm: 87,138 unknowns, the iteration reaches its cap (the
    calibration's refusal before the fallback); the factorization (about 1.2 GB measured) solves it."""
    from simcase.studio import cad_replay
    real = cad_replay.replay

    def replay(doc, *args, **kwargs):
        if isinstance(doc, dict) and doc.get("studies"):
            doc = dict(doc, studies=[{k: v for k, v in s.items() if k != "element_order"} for s in doc["studies"]])
        return real(doc, *args, **kwargs)
    monkeypatch.setattr(cad_replay, "replay", replay)
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    doc = bimetal_cantilever(1.0)
    reply = cad_study.run(doc, "study99", 1.0, None, jobs=Jobs())
    assert reply.get("ok"), {k: reply.get(k) for k in ("code", "params", "refused")}
    mesh = reply["record"]["mesh"]
    assert 3 * (mesh["nodes"] + mesh["quadratic_nodes"]) == 87_138
    s = reply["record"]["values"]
    assert s["reactions_n"]["bc1"][2] == pytest.approx(100.0, rel=1e-9)
    assert abs(s["stress_work_j"] - s["load_work_j"]) <= 1e-9 * abs(s["load_work_j"])


def test_a_stiff_plate_in_soft_air_is_factored_where_its_iteration_is_not_accepted(native, monkeypatch):
    """Studio's soft-air case (data/cad_order2_soft_air.json): a stiffness ratio of 7e7 between the plate and the
    air around it; 79,353 ten-node unknowns at h 3 mm, within the fallback's memory model at 8,192 MB."""
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    case = json.loads((Path(__file__).parent / "data" / "cad_order2_soft_air.json").read_text())
    reply = cad_study.run(case["doc"], case["study"], case["h_mm"], None, jobs=Jobs())
    assert reply.get("ok"), {k: reply.get(k) for k in ("code", "params", "refused")}
    mesh = reply["record"]["mesh"]
    unknowns = 3 * (mesh["nodes"] + mesh["quadratic_nodes"])
    assert unknowns == 79_353 and cad_limits.factor_mb_p2(unknowns) <= 8192
    s = reply["record"]["values"]["structure"]
    assert np.abs(s["force_balance_n"]).max() <= 1e-9 * s["thermal_force_n"]
    assert abs(s["stress_work_j"] - s["load_work_j"]) <= 1e-9 * max(abs(s["load_work_j"]), s["thermal_work_j"])


@pytest.fixture
def broken_pyamg(tmp_path, monkeypatch):
    """A ``pyamg`` that Python finds but that fails to import, as a PyAMG built for another NumPy does."""
    package = tmp_path / "pyamg"
    package.mkdir()
    (package / "__init__.py").write_text('raise ImportError("numpy.core.multiarray failed to import\\nmore")\n')
    monkeypatch.syspath_prepend(str(tmp_path))
    for name in [m for m in sys.modules if m == "pyamg" or m.startswith("pyamg.")]:
        monkeypatch.delitem(sys.modules, name)


def test_a_pyamg_that_does_not_load_is_reported_and_the_iteration_takes_the_diagonal(broken_pyamg, monkeypatch):
    import simcase
    from simcase.studio import cad_structure_p2
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    status = simcase.amg_status()
    assert status == dict(available=False, installed=True,
                          reason="ImportError: numpy.core.multiarray failed to import")
    assert simcase.amg_available() is False and cad_structure_p2.preconditioner() == "diagonal"
    exc = ValueError("the elastic system of 260,985 unknowns was not solved: the iteration was not accepted (its cap, "
                     "its correction test or a check of the solve), and direct_fallback is off, so nothing was factored")
    refused = cad_structure_p2.unsolved_refusal(exc, 263_016)
    assert refused["params"]["preconditioner"] == "diagonal"
    assert ("PyAMG is installed on the server but could not be loaded "
            "(ImportError: numpy.core.multiarray failed to import)") in refused["refused"]
    assert "installing PyAMG" not in refused["refused"]


def test_without_pyamg_the_status_says_not_installed(monkeypatch):
    import importlib.util
    import simcase
    real = importlib.util.find_spec
    monkeypatch.setattr(importlib.util, "find_spec", lambda name, *a: None if name == "pyamg" else real(name, *a))
    assert simcase.amg_status() == dict(available=False, installed=False, reason=None)
    assert simcase.amg_available() is False


class StoppedChild:
    """A solve child that answers at once with the memory watchdog's refusal, as one stopped at the limit does."""

    def __init__(self, limit_mb):
        from simcase.studio import cad_memory
        self.line = (json.dumps(cad_memory.refusal(limit_mb, 1234.5, "rss_watchdog")) + "\n").encode()
        self.stdout, self.stdin = io.BytesIO(self.line), io.BytesIO()
        self.returncode, self.args = 0, ["stopped"]

    def communicate(self, data=None, timeout=None):
        return self.line, b""

    def wait(self, timeout=None):
        return 0

    def kill(self):
        pass


def stop_first_solve(monkeypatch):
    """The run's first solve child is stopped at the memory limit; the referee and any later child are real."""
    from simcase.studio import cad_memory
    real, solves = cad_memory.popen, []

    def popen(args, limit_mb, **kwargs):
        if args[-1] in ("simcase.studio.cad_study", "simcase.studio.cad_runs"):
            solves.append(args[-1])
            if len(solves) == 1:
                return StoppedChild(limit_mb)
        return real(args, limit_mb, **kwargs)
    monkeypatch.setattr(cad_memory, "popen", popen)
    return solves


def displacement(record):
    return np.frombuffer(base64.b64decode(record["field"]["displacement_m"]), dtype="<f8")


def test_a_solve_stopped_at_the_memory_limit_is_solved_again_without_factoring(native, monkeypatch):
    """Section 15.4: the bimetal cantilever at h 2 mm (18,759 unknowns), its first solve stopped at the limit, is solved
    once more on the same mesh with the factorization forbidden; the record's solver says so (section 15.5)."""
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    doc = bimetal_cantilever(2.0)
    plain = cad_study.run(doc, "study99", 2.0, None, jobs=Jobs())
    assert plain["ok"] and "memory_stop" not in plain["record"]["solver"], plain
    solves = stop_first_solve(monkeypatch)
    again = cad_study.run(doc, "study99", 2.0, None, jobs=Jobs())
    assert again["ok"], again
    assert solves == ["simcase.studio.cad_study"] * 2
    solver = again["record"]["solver"]
    assert solver["memory_stop"] == dict(limit_mb=8192, peak_mb=1234.5, mechanism="rss_watchdog")
    assert solver["factorized"] is False and solver["iterations"] > 0
    u, ref = displacement(again["record"]), displacement(plain["record"])
    assert np.abs(u - ref).max() <= 1e-8 * np.abs(ref).max()


def test_with_too_little_time_left_the_first_memory_stop_stands_and_says_why(native, monkeypatch):
    from simcase.studio import cad_structure_p2
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    monkeypatch.setattr(cad_structure_p2, "RETRY_MIN_S", 10 ** 6)
    solves = stop_first_solve(monkeypatch)
    out = cad_study.run(bimetal_cantilever(2.0), "study99", 2.0, None, jobs=Jobs())
    assert out["code"] == "CAD_RESULT_LIMIT" and out["params"]["reason"] == "memory", out
    assert "It was not solved again with the iteration alone: only" in out["refused"]
    assert solves == ["simcase.studio.cad_study"]


def test_the_job_route_solves_again_after_a_memory_stop(native, monkeypatch):
    import time
    from simcase.studio import cad_runs
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    solves = stop_first_solve(monkeypatch)
    class Slots(Jobs):
        def child_running(self):
            return False
    runs = cad_runs.CadRuns(Slots())
    started = runs.start(bimetal_cantilever(2.0), "study99", 2.0)
    assert started["ok"], started
    end = time.monotonic() + 600
    while time.monotonic() < end:
        status = runs.status(started["run"])
        if status["status"] in ("done", "refused", "cancelled"):
            break
        time.sleep(0.1)
    assert status["status"] == "done", status
    assert solves == ["simcase.studio.cad_runs"] * 2
    assert status["record"]["solver"]["memory_stop"]["mechanism"] == "rss_watchdog"
    assert status["record"]["solver"]["factorized"] is False


def test_only_an_order_2_structural_memory_stop_is_solved_again():
    from simcase.studio import cad_memory, cad_structure_p2
    stop = cad_memory.refusal(8192, 900.0, "rss_watchdog")
    order2 = dict(kind="structural", study=dict(kind="structural", element_order=2))
    assert cad_structure_p2.retry_after_memory_stop(stop, order2)
    assert cad_structure_p2.retry_after_memory_stop(stop, dict(order2, kind="thermo_structural"))
    assert not cad_structure_p2.retry_after_memory_stop(stop, dict(kind="structural", study=dict(kind="structural")))
    assert not cad_structure_p2.retry_after_memory_stop(stop, dict(order2, **{cad_structure_p2.RETRY_KEY: True}))
    assert not cad_structure_p2.retry_after_memory_stop(stop, dict(kind="steady_heat", study=dict(kind="steady_heat",
                                                                                                    element_order=2)))
    other = dict(ok=False, code="CAD_STRUCTURE", params=dict(reason="unsolved"), refused="x")
    assert not cad_structure_p2.retry_after_memory_stop(other, order2)
    assert cad_structure_p2.with_memory_stop(dict(other), stop) == other
    assert cad_structure_p2.with_memory_stop(dict(solver=None), stop) == dict(solver=None)


@pytest.mark.skipif(sys.platform != "linux", reason="one real memory stop, measured on Linux")
def test_a_real_memory_stop_of_a_factorization_is_solved_again_without_factoring(native, monkeypatch, tmp_path):
    """The bimetal cantilever at h 1 mm (87,138 unknowns): factoring it peaks at about 1,210 MB, its AMG iteration at
    about 680 MB. Under a 1,050 MB limit, with the factor guard told to answer "fits" in the solve child (the only
    thing replaced: a ``sitecustomize`` on the child's path), the real watchdog stops the factorization and the run
    solves the structure again without factoring."""
    pytest.importorskip("pyamg")
    hook = tmp_path / "hook"
    hook.mkdir()
    (hook / "sitecustomize.py").write_text(
        "import os\n"
        "if os.environ.get('OPENPHYSICS_TEST_TRUST_FACTOR'):\n"
        "    from simcase.studio import cad_fill\n"
        "    cad_fill.check = lambda lifted, prescribed: dict(fits=True, factor_mb=0.0, method='referee')\n")
    monkeypatch.syspath_prepend(str(hook))          # the solve child's PYTHONPATH is the parent's sys.path
    monkeypatch.setenv("OPENPHYSICS_TEST_TRUST_FACTOR", "1")
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, "1050")
    out = cad_study.run(bimetal_cantilever(1.0), "study99", 1.0, None, jobs=Jobs())
    assert out["ok"], out
    solver = out["record"]["solver"]
    stop = solver["memory_stop"]
    assert stop["limit_mb"] == 1050 and stop["mechanism"] in ("rss_watchdog", "rlimit_as"), stop
    assert stop["peak_mb"] is None or stop["peak_mb"] > 900, stop
    assert solver["factorized"] is False and solver["preconditioner"] == "amg" and solver["iterations"] > 0


def test_an_iteration_stopped_for_time_has_its_own_words_and_params(monkeypatch):
    import simcase
    from simcase.studio import cad_structure_p2
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    monkeypatch.setattr(simcase, "amg_available", lambda: True)
    monkeypatch.setattr(cad_limits, "machine_mb", lambda: 16_000.0)
    exc = ValueError("the elastic system of 260,985 unknowns was not solved: the iteration would not have finished "
                     "before its deadline (after 400 iterations in 300 s it needed at least 1200 s), and "
                     "direct_fallback is off, so nothing was factored")
    exc.iteration_stopped = dict(elapsed_s=300.04, at_least_s=1200.0, iterations=400)
    check = dict(fits=False, factor_mb=9876.2, method="referee")
    refused = cad_structure_p2.unsolved_refusal(exc, 263_016, check)
    assert refused["code"] == "CAD_STRUCTURE" and refused["params"] == dict(
        reason="unsolved", unknowns=263_016, factor_mb=9877, limit_mb=8192, preconditioner="amg", element_order=2,
        stopped="time", elapsed_s=300.0, at_least_s=1200.0, iterations=400, factor_check="referee")
    assert ("its iteration (amg preconditioner) would not finish within the run's time: after 400 iterations in "
            "300 s it needed at least 1200 s.") in refused["refused"]
    assert "larger mesh size or element order 1" in refused["refused"]
    assert refused["refused"].endswith("With a memory limit of at least 9,877 MB (the server's "
                                       "OPENPHYSICS_CAD_MEMORY_LIMIT_MB) it would be factored instead.")
    # a bound that is not a number (its check stopped at its own limit, or failed) names no memory limit
    for method in ("referee_capped", "referee_failed"):
        capped = cad_structure_p2.unsolved_refusal(exc, 263_016, dict(check, method=method, reason="x"))
        assert not capped["refused"].endswith("it would be factored instead.")
        assert capped["params"]["factor_check"] == method and capped["params"]["stopped"] == "time"
    # nor one the machine does not have, or where the machine's memory is not known: raising the limit cannot help
    for machine in (9_000.0, None):
        monkeypatch.setattr(cad_limits, "machine_mb", lambda machine=machine: machine)
        small = cad_structure_p2.unsolved_refusal(exc, 263_016, check)
        assert not small["refused"].endswith("it would be factored instead.")
        assert small["params"] == refused["params"]
    # a check that fits gave the solve its factorization to fall back on: such a refusal cannot come from it, and
    # it is not worded as one (no factor_check "n2" in an unsolved refusal)
    for fits in (dict(fits=True, factor_mb=812.0, method="n2"), dict(check, fits=True, factor_mb=7000.0)):
        assert cad_structure_p2.unsolved_refusal(exc, 263_016, fits) is None


def test_the_solve_child_takes_its_time_left_from_its_inputs(monkeypatch):
    import time
    from simcase.studio import cad_structure_p2
    inputs = {"kind": "structural", cad_structure_p2.TIME_LEFT_KEY: 100.0}
    before = time.monotonic()
    cad_structure_p2.take_time_left(inputs)
    assert inputs == {"kind": "structural"}                  # removed: nothing after it sees the key
    left = cad_structure_p2._time_limit_s()
    reserve = cad_structure_p2.DEADLINE_RESERVE_S
    assert reserve == 5 and 100.0 - reserve - (time.monotonic() - before) <= left <= 100.0 - reserve
    cad_structure_p2.take_time_left({cad_structure_p2.TIME_LEFT_KEY: 1.0})
    assert cad_structure_p2._time_limit_s() == 0.0
    cad_structure_p2.take_time_left({})
    assert cad_structure_p2._time_limit_s() is None


@pytest.fixture
def no_factoring(tmp_path, monkeypatch):
    """The factor guard answers "does not fit" in the solve child (a ``sitecustomize`` on the child's path): its
    elastic system is iterated alone."""
    pytest.importorskip("pyamg")
    hook = tmp_path / "hook"
    hook.mkdir()
    (hook / "sitecustomize.py").write_text(
        "import os\n"
        "if os.environ.get('OPENPHYSICS_TEST_NO_FACTOR'):\n"
        "    from simcase.studio import cad_fill\n"
        "    cad_fill.check = lambda lifted, prescribed: dict(fits=False, factor_mb=1e5, method='referee')\n")
    monkeypatch.syspath_prepend(str(hook))
    monkeypatch.setenv("OPENPHYSICS_TEST_NO_FACTOR", "1")
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)


@pytest.fixture
def slow_iteration(no_factoring, tmp_path, monkeypatch):
    """The solve child's iteration waits 0.3 s at each look at its time: the bimetal cantilever at h 2 mm looks 23 times in its 230
    iterations, so it needs about 7 s on any machine. Without the wait a fast one finishes it in the 2 s that the tests leave."""
    with open(tmp_path / "hook" / "sitecustomize.py", "a") as hook:
        hook.write("    import time\n"
                   "    from galerkin import _spd_solve\n"
                   "    over = _spd_solve.TimeBudget.over\n"
                   "    _spd_solve.TimeBudget.over = lambda self: (time.sleep(0.3), over(self))[1]\n")


def assert_stopped_for_time(out):
    assert out.get("code") == "CAD_STRUCTURE", out
    params = out["params"]
    assert params["reason"] == "unsolved" and params["stopped"] == "time" and params["preconditioner"] == "amg"
    assert params["iterations"] >= 10 and params["at_least_s"] >= params["elapsed_s"] >= 0.0, params
    assert "would not finish within the run's time" in out["refused"]


def test_a_run_with_no_time_left_for_its_iteration_stops_it_and_says_why(native, slow_iteration, monkeypatch):
    """The bimetal cantilever at h 2 mm (18,759 unknowns, 230 AMG iterations) with the run's
    time limit at the answer's reserve plus 2 s: the child's iteration has no time and stops at its first check."""
    from simcase.studio import cad_structure_p2
    monkeypatch.setattr(cad_study, "TIME_LIMIT_S", cad_structure_p2.DEADLINE_RESERVE_S + 2)
    assert_stopped_for_time(cad_study.run(bimetal_cantilever(2.0), "study99", 2.0, None, jobs=Jobs()))


def test_the_job_route_gives_its_child_the_run_s_time_left(native, slow_iteration, monkeypatch):
    import time
    from simcase.studio import cad_runs, cad_structure_p2
    monkeypatch.setattr(cad_runs, "TIME_LIMIT_S", cad_structure_p2.DEADLINE_RESERVE_S + 2)

    class Slots(Jobs):
        def child_running(self):
            return False
    runs = cad_runs.CadRuns(Slots())
    started = runs.start(bimetal_cantilever(2.0), "study99", 2.0)
    assert started["ok"], started
    end = time.monotonic() + 120
    while time.monotonic() < end:
        status = runs.status(started["run"])
        if status["status"] in ("done", "refused", "cancelled"):
            break
        time.sleep(0.1)
    assert status["status"] == "refused", status
    assert_stopped_for_time(status)


def test_an_iteration_not_accepted_after_a_memory_stop_says_what_happened(monkeypatch):
    """The second solve after a memory stop iterates alone (factor_check "memory_stop"); its refusal says the
    factorization was stopped at the limit, never "it would need about N MB, over the limit": the compact bound
    (here 365 MB) can lie far under the limit after a stop. factor_mb is the limit it was stopped at."""
    import simcase
    from simcase.studio import cad_structure_p2
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    monkeypatch.setattr(simcase, "amg_available", lambda: True)
    exc = ValueError("the elastic system of 18,420 unknowns was not solved: the iteration was not accepted (its cap, "
                     "its correction test or a check of the solve), and direct_fallback is off, so nothing was factored")
    check = dict(fits=False, factor_mb=cad_limits.factor_mb_p2(18_759), method="memory_stop")
    assert check["factor_mb"] < 8192
    refused = cad_structure_p2.unsolved_refusal(exc, 18_759, check)
    assert refused["params"] == dict(reason="unsolved", unknowns=18_759, factor_mb=8192, limit_mb=8192,
                                     preconditioner="amg", element_order=2, factor_check="memory_stop")
    assert ("was not solved: its factorization was stopped at the 8,192 MB memory limit, and its iteration (amg "
            "preconditioner) alone was not accepted.") in refused["refused"]
    assert "would need about" not in refused["refused"] and "over the" not in refused["refused"]
    # stopped for time as well: the same words first, and no memory limit to raise (none is known to be enough)
    exc.iteration_stopped = dict(elapsed_s=12.0, at_least_s=60.0, iterations=40)
    monkeypatch.setattr(cad_limits, "machine_mb", lambda: 16_000.0)
    slow = cad_structure_p2.unsolved_refusal(exc, 18_759, check)
    assert "its factorization was stopped at the 8,192 MB memory limit, and its iteration" in slow["refused"]
    assert slow["params"]["factor_check"] == "memory_stop" and slow["params"]["factor_mb"] == 8192
    assert cad_limits.LIMIT_VARIABLE not in slow["refused"]


def test_a_memory_stop_then_an_iteration_not_accepted_is_refused_with_its_own_words(native, monkeypatch, tmp_path):
    """Through the run: the first solve child stopped at the limit (StoppedChild), the second one real with its
    factorization forbidden and only the diagonal preconditioner (a sitecustomize on its path), which does not solve
    the bimetal cantilever at h 2 mm (18,759 unknowns, 2,641 iterations to its cap). The compact bound, 365 MB, is far
    under the 8,192 MB limit; the refusal says the factorization was stopped at the limit."""
    hook = tmp_path / "hook"
    hook.mkdir()
    (hook / "sitecustomize.py").write_text(
        "import os\n"
        "if os.environ.get('OPENPHYSICS_TEST_DIAGONAL'):\n"
        "    from simcase import structure3d_p2\n"           # where simcase's lazy names come from
        "    structure3d_p2.amg_available = lambda: False\n")
    monkeypatch.syspath_prepend(str(hook))
    monkeypatch.setenv("OPENPHYSICS_TEST_DIAGONAL", "1")
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    solves = stop_first_solve(monkeypatch)
    out = cad_study.run(bimetal_cantilever(2.0), "study99", 2.0, None, jobs=Jobs())
    assert solves == ["simcase.studio.cad_study"] * 2
    assert out.get("code") == "CAD_STRUCTURE" and out["params"]["factor_check"] == "memory_stop", out
    assert out["params"]["factor_mb"] == out["params"]["limit_mb"] == 8192
    assert "its factorization was stopped at the 8,192 MB memory limit" in out["refused"]
    assert "would need about" not in out["refused"]
