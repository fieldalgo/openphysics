# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The memory model of Studio CAD runs (cad_document_v12.md sections 8 and 15) against the runs it was
fitted to (data/cad_memory_calibration.json, with the code, worker, kernel and processor they were measured
on): every measured run is at or below its model, the factors used before meshing cover every measured
ratio, and the limit takes the server's setting.
"""
import json
import math
from pathlib import Path

import pytest
import cad_worker


from simcase.studio import cad_limits

DATA = json.loads((Path(__file__).parent / "data" / "cad_memory_calibration.json").read_text())
RUNS = DATA["runs"]


def test_the_calibration_covers_each_kind_and_fixture():
    assert len(RUNS) == 66
    assert {r["solve"] for r in RUNS} == set(cad_limits.SLOPES)
    assert {r["fixture"] for r in RUNS} == {"plate", "cylinder", "stacked_bond", "beam", "bimetal"}
    assert sum(r["kind"] == "cantilever" for r in RUNS) == 6


@pytest.mark.parametrize("run", RUNS, ids=lambda r: f"{r['fixture']}-{r['h']}-{r['kind']}")
def test_every_measured_run_is_at_or_below_its_model(run):
    steps = 10 if run["kind"] == "transient_heat" else 0
    model = cad_limits.memory_mb([run["solve"]], run["tetrahedra"], run["nodes"], steps)
    assert run["peak_children_mb"] <= model + 1e-9, (run, model)


def test_the_factors_before_meshing_cover_every_measured_mesh():
    meshes = {(r["fixture"], r["h"]): r for r in RUNS}
    assert max(r["tetrahedra"] / r["estimate"] for r in meshes.values()) <= cad_limits.ESTIMATE_FACTOR
    assert max(r["nodes"] / r["tetrahedra"] for r in meshes.values()) <= cad_limits.NODES_PER_TETRAHEDRON
    for r in meshes.values():
        tetrahedra, nodes = cad_limits.before_meshing(r["estimate"])
        assert tetrahedra >= r["tetrahedra"] and nodes >= r["nodes"]


def test_the_transient_history_counts_only_the_steps_beyond_the_calibration():
    base = cad_limits.memory_mb(["transient_heat"], 50_000, 10_000, steps=10)
    assert cad_limits.memory_mb(["transient_heat"], 50_000, 10_000, steps=3) == base
    assert cad_limits.memory_mb(["transient_heat"], 50_000, 10_000, steps=110) == pytest.approx(base + 8e-6 * 100 * 10_000)


def test_a_run_of_several_solves_takes_the_largest():
    joule = cad_limits.solve_kinds({"kind": "joule"})
    assert joule == ["electric", "steady_heat"]
    assert cad_limits.memory_mb(joule, 10_000, 2_000) == cad_limits.memory_mb(["electric"], 10_000, 2_000)
    heat = {"kind": "transient_heat", "time": {"end_s": 1, "steps": 400}}
    thermo = {"kind": "thermo_structural", "reference_kelvin": 300, "heat": "study1"}
    assert cad_limits.solve_kinds(thermo, heat) == ["transient_heat", "structural"]
    assert cad_limits.steps_of(thermo, heat) == 400 and cad_limits.steps_of(thermo) == 0
    assert cad_limits.solve_kinds(None) == ["steady_heat"]


def test_the_limit_takes_the_servers_setting(monkeypatch):
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    assert cad_limits.limit_mb() == 8192
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, "2048")
    assert cad_limits.limit_mb() == 2048
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, "0")
    with pytest.raises(ValueError, match="positive"):
        cad_limits.limit_mb()
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, "115.5")          # whole MB only (section 8)
    with pytest.raises(ValueError, match="whole"):
        cad_limits.limit_mb()
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, "4096.0")
    assert cad_limits.limit_mb() == 4096 and isinstance(cad_limits.limit_mb(), int)


def test_a_refusals_estimate_is_rounded_up_and_keeps_its_verdict(monkeypatch):
    """The estimate of a memory refusal is whole MB rounded up; with a whole limit the verdict is the
    unrounded value's: a model just over the limit is refused, one at it is not."""
    kinds, estimate = ["steady_heat"], 1000.0
    exact = cad_limits.memory_mb(kinds, *cad_limits.before_meshing(estimate))
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, str(math.floor(exact)))
    refused = cad_limits.before_meshing_refusal(estimate, kinds)
    assert refused["params"]["estimate"] == math.ceil(exact) and isinstance(refused["params"]["estimate"], int)
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, str(math.ceil(exact)))
    assert cad_limits.before_meshing_refusal(estimate, kinds) is None


# ---- the refusals on live runs (they need the CAD worker and the compiled mesher) -----------------

@pytest.fixture
def native():
    worker = cad_worker.worker_path()
    if not worker or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def plate_run(study_kind):
    from test_studio_cad_study import POTENTIALS, document
    return document("plate", POTENTIALS, dict(kind=study_kind))


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


def test_a_first_order_structure_within_its_element_limit_is_not_refused_for_memory_before_meshing(monkeypatch):
    """cad_document_v16.md section 21.2: solved once, alone or after its heat, it is taken at 1.2 times the count, and at the
    default limit the memory refuses it from about 740,000 counted tetrahedra, above the element limit of 600,000. A coupled
    loop, several meshes (``once`` False), order 2 and the kinds beside a structure keep the count's own factor."""
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    refused = lambda n, kinds, once: cad_limits.before_meshing_refusal(n, kinds, 10, once)
    for kinds in (["structural"], ["steady_heat", "structural"], ["transient_heat", "structural"]):
        assert refused(600000, kinds, True) is None and refused(740000, kinds, True) is None
        assert refused(741000, kinds, True)["params"]["reason"] == "memory"
        assert refused(477000, kinds, False) is None and refused(478000, kinds, False)["params"]["reason"] == "memory"
        t, n = cad_limits.before_meshing(100000)
        assert cad_limits.expected_memory_mb(kinds, t, n, 10, True) == pytest.approx(145 + 9.061 * 120)
    for kinds in (["steady_heat"], ["electric"], ["structural_p2"], ["steady_heat", "structural_p2"]):
        t, n = cad_limits.before_meshing(100000)
        assert cad_limits.expected_memory_mb(kinds, t, n, 10, True) == cad_limits.expected_memory_mb(kinds, t, n, 10)


def test_a_run_over_the_memory_limit_is_refused_before_meshing(native, monkeypatch):
    from simcase.studio import cad_mesh, cad_study
    cad_mesh._cache.clear()
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, "100")                      # below BASE_MB: every run
    reply = cad_study.run(plate_run("electric"), "study99", 2.0, None, jobs=Jobs())
    assert reply["code"] == "CAD_MESH_LIMIT", reply
    params = reply["params"]
    assert params["reason"] == "memory" and params["limit"] == 100 and params["estimate"] > 145
    assert not cad_mesh._cache                                                # nothing was meshed


def test_a_run_over_the_memory_limit_on_its_mesh_is_refused_after_meshing(native, monkeypatch):
    from simcase.studio import cad_mesh, cad_study
    cad_mesh._cache.clear()
    monkeypatch.setattr(cad_limits, "ESTIMATE_FACTOR", 0.01)                  # let the estimate pass
    expected_mesh = cad_limits.memory_mb(["electric"], 1017, 349)             # the plate at h 2: 1017, 349
    limit = math.floor(expected_mesh)                                          # whole MB just below the model
    assert limit < expected_mesh
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, str(limit))
    reply = cad_study.run(plate_run("electric"), "study99", 2.0, None, jobs=Jobs())
    assert reply["code"] == "CAD_RESULT_LIMIT", reply
    assert reply["params"] == {"reason": "memory", "values": pytest.approx(expected_mesh), "limit": limit}


def test_the_element_refusal_carries_its_numbers(native, monkeypatch):
    from simcase.studio import cad_mesh, cad_study
    monkeypatch.setattr(cad_mesh, "HEAT_ELECTRIC_LIMIT", 10)         # an electric run's (section 24)
    reply = cad_study.run(plate_run("electric"), "study99", 2.0, None, jobs=Jobs())
    assert reply["code"] == "CAD_MESH_LIMIT" and reply["params"]["reason"] == "elements", reply
    assert reply["params"]["limit"] == 10 and reply["params"]["estimate"] > 10


def test_a_run_within_the_limit_is_not_refused(native, monkeypatch):
    from simcase.studio import cad_study
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    assert cad_study.run(plate_run("electric"), "study99", 2.0, None, jobs=Jobs())["ok"]
