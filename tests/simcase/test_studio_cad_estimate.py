# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""POST /api/model3d/cad/estimate (cad_document_v12.md section 8): the calibrated estimate before meshing, the
refusals a run gives before meshing, and a sweep's estimate per point. Needs the pinned CAD worker and the
compiled mesher."""
import copy
import json
import math
from pathlib import Path

import pytest
import cad_worker


from simcase.studio import cad_limits, cad_mesh, cad_study

RECORDS = json.loads((Path(__file__).parent / "cad_study_records.json").read_text())["records"]
KEYS = ["ok", "tetrahedra", "nodes", "memory_mb", "memory_advice_mb", "time_s", "counted", "margin", "time_margin", "limits"]


@pytest.fixture(autouse=True)
def native():
    if not cad_worker.worker_path():
        pytest.skip("Pinned CAD worker required")
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Compiled mesher required")


def record_case(name):
    r = RECORDS[name]
    return copy.deepcopy(r["document"]), r.get("study"), r["settings"]["h_mm"]


def expected_of(doc, study, h):
    """The expected tetrahedra (cad_mesh.estimate_tetrahedra) the run's checks give."""
    checked = cad_study.check(doc, study, h)
    prepared = dict(checked["prepared"], doc=checked["model"])
    estimate, refusal = cad_mesh.limits_before_meshing(prepared)
    assert refusal is None
    return estimate, cad_study.solve_profile(checked)


@pytest.mark.parametrize("name", ["electric", "transient_heat", "joule"])
def test_a_study_run_is_estimated_from_the_calibrated_model(name):
    doc, study, h = record_case(name)
    out = cad_study.estimate(doc, study, h)
    assert list(out) == KEYS and out["ok"] is True, out
    expected, (kinds, steps) = expected_of(doc, study, h)
    t, n = cad_limits.ESTIMATE_FACTOR * expected, cad_limits.NODES_PER_TETRAHEDRON * cad_limits.ESTIMATE_FACTOR * expected
    assert out["tetrahedra"] == math.ceil(t) and out["nodes"] == math.ceil(n)
    # cad_document_v16.md section 21.2: the count the figures scale, and the factor
    assert out["counted"] == math.ceil(expected) and out["margin"] == cad_limits.ESTIMATE_FACTOR == 1.86
    assert out["memory_mb"] == math.ceil(cad_limits.memory_mb(kinds, t, n, steps))
    # and the time's own factor, where the study solves once
    assert out["time_margin"] == cad_limits.TIME_FACTOR == 1.2
    assert out["time_s"] == math.ceil(cad_limits.time_s(kinds, 1.2 * expected, steps) * 10 - 1e-9) / 10
    # cad_document_v16.md section 24: a heat or electric run's mesh limit
    assert out["limits"] == {"tetrahedra": 900000, "memory_mb": 8192.0, "time_s": 900}


def test_the_estimate_bounds_the_mesh_of_the_run():
    """The calibrated tetrahedra and nodes are at least what meshing gives (the factors of section 15)."""
    doc, study, h = record_case("electric")
    out = cad_study.estimate(doc, study, h)
    r = RECORDS["electric"]
    assert out["tetrahedra"] >= r["mesh"]["tetrahedra"] and out["nodes"] >= r["mesh"]["nodes"], (out, r["mesh"])


def test_the_steady_heat_run_without_a_study():
    """Without a study, the steady heat run: the heat route's checks and the steady heat model."""
    from simcase.studio import cad_heat
    doc, _, h = record_case("transient_heat")
    out = cad_study.estimate(doc, None, h)
    assert list(out) == KEYS and out["ok"] is True, out
    checked = cad_heat.check(doc, h)
    expected, refusal = cad_mesh.limits_before_meshing(dict(checked["prepared"], doc=checked["model"]))
    assert refusal is None
    t = cad_limits.ESTIMATE_FACTOR * expected
    assert out["tetrahedra"] == math.ceil(t)
    assert out["memory_mb"] == math.ceil(cad_limits.memory_mb(["steady_heat"], t, cad_limits.NODES_PER_TETRAHEDRON * t))
    assert out["time_s"] == math.ceil(cad_limits.time_s(["steady_heat"], 1.2 * expected) * 10 - 1e-9) / 10


def test_the_refusals_before_meshing_come_in_order(monkeypatch):
    doc, study, h = record_case("electric")
    # section 24: an electric run is refused before meshing past 1.5 x 900,000 (h / 60 counts about 1,083,000)
    small = cad_study.estimate(doc, study, h / 70)
    assert small["code"] == "CAD_MESH_LIMIT" and small["params"]["reason"] == "elements", small
    assert small["params"]["limit"] == 900000 and small["params"]["estimate_limit"] == 1350000
    assert small["params"]["estimate"] > 1350000
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, "100")
    tight = cad_study.estimate(doc, study, h)
    assert tight["code"] == "CAD_MESH_LIMIT" and tight["params"]["reason"] == "memory", tight
    assert tight["params"]["limit"] == 100.0 and tight["params"]["estimate"] > 100.0
    both = cad_study.estimate(doc, study, h / 70)                              # over both: elements first
    assert both["params"]["reason"] == "elements"


def test_a_refusal_of_the_run_is_the_answer():
    doc, study, h = record_case("electric")
    assert cad_study.estimate(doc, "study1234", h)["code"] == "CAD_ID_UNKNOWN"
    assert cad_study.estimate(doc, study, -1)["code"] == "CAD_MESH_SIZE"


def sweep_document(values):
    doc, study, h = record_case("electric")
    doc["version"] = 12
    doc["studies"].append({"id": "study98", "name": "S", "kind": "sweep", "study": study,
                           "parameter": {"kind": "material", "material": "mat90", "key": "electrical_conductivity"},
                           "values": values})
    return doc, h


def test_a_sweep_gives_one_entry_per_point_and_the_sum_of_their_times():
    doc, h = sweep_document([1e6, 1e7, 1e8])
    out = cad_study.estimate(doc, "study98", h)
    assert list(out) == ["ok", "points", "time_s", "limits"] and out["ok"] is True, out
    assert len(out["points"]) == 3 and all(p["ok"] for p in out["points"]), out
    assert {p["tetrahedra"] for p in out["points"]} == {out["points"][0]["tetrahedra"]}  # the geometry is the same
    assert out["time_s"] == pytest.approx(sum(p["time_s"] for p in out["points"]), abs=0.1 + 1e-9)


def test_the_route_answers_as_the_function():
    from fastapi.testclient import TestClient
    from simcase.studio import app
    doc, study, h = record_case("electric")
    reply = TestClient(app).post("/api/model3d/cad/estimate", json=dict(doc=doc, study=study, h_mm=h)).json()
    assert reply == json.loads(json.dumps(cad_study.estimate(doc, study, h)))


def test_a_sweep_on_a_missing_material_is_the_readers_refusal():
    doc, h = sweep_document([1e6, 1e7])
    doc["studies"][-1]["parameter"]["material"] = "mat404"
    out = cad_study.estimate(doc, "study98", h)
    assert (out["ok"], out["code"], out["path"]) == (False, "CAD_ID_UNKNOWN", "/studies/1/parameter/material"), out


def test_a_refusals_estimate_is_the_routes_value(monkeypatch):
    """Section 8: a memory refusal's estimate is the route's memory_mb for the same document and settings, and an
    element refusal's a whole count of tetrahedra."""
    doc, study, h = record_case("electric")
    answer = cad_study.estimate(doc, study, h)
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, str(answer["memory_mb"] - 1))
    refused = cad_study.estimate(doc, study, h)
    p = refused["params"]
    assert {k: p[k] for k in ("reason", "estimate", "limit")} == {"reason": "memory", "estimate": answer["memory_mb"],
                                                                 "limit": answer["memory_mb"] - 1}
    # section 21.4: with the count's keys beside them
    assert set(p) - {"reason", "estimate", "limit"} == {"tetrahedra", "volume_tetrahedra", "whole", "h_mm",
                                                        "curve_tolerance_mm", "graded_share"}
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, str(answer["memory_mb"]))
    assert cad_study.estimate(doc, study, h)["ok"] is True
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, "8192")
    elements = cad_study.estimate(doc, study, h / 70)["params"]       # over 1.5 x 900,000 (section 24)
    assert elements["reason"] == "elements" and isinstance(elements["estimate"], int)
    checked = cad_study.check(doc, study, h / 70)
    plc = cad_mesh.Plc(checked["prepared"]["solid"])
    expected = cad_mesh.estimate_tetrahedra(plc, cad_mesh.SizeField(checked["model"], plc, h / 70))
    assert elements["estimate"] == math.ceil(expected) and expected > 1350000


@pytest.mark.parametrize("face, reach", [("LEFT", 4.0), ("BOTTOM", 2.0), ("START", 1.0)])
@pytest.mark.parametrize("kind", ["structural", "thermo_structural"])
def test_a_large_structure_s_time_by_how_far_it_reaches_from_its_supports(face, reach, kind):
    """cad_document_v16.md section 24: a 20 x 10 x 5 mm block held on one face. Held at its end it reaches four times its
    smallest extent and is factored at once, in the plain sum's time; held on a longer face it iterates, and may be long."""
    import test_studio_cad_thermoelastic as te
    thermal = kind == "thermo_structural"
    held = [dict(id="bc81", kind="fixed", faces=[getattr(te, face)])]
    heated = [dict(id="bc80", kind="fixed_temperature", kelvin=400.0, faces=[te.RIGHT])]
    study = dict(kind=kind, **({"reference_kelvin": 300.0} if thermal else {}))
    doc = te.v14(held + (heated if thermal else []), study, te.SYNTHETIC)
    out = cad_study.estimate(doc, "study99", 0.21)
    count, (kinds, steps) = expected_of(doc, "study99", 0.21)
    plain = cad_limits.expected_time_s(kinds, count, steps, once=True)
    large = cad_limits.large_structure_s(kinds, count, count)
    assert 500_000 < count < 600_000 and large > plain
    prepared = cad_study.check(doc, "study99", 0.21)["prepared"]
    tags = {getattr(te, face)}
    assert cad_mesh.least_reach(prepared, "body3", [tags] * 3) == pytest.approx(reach, rel=1e-9)
    assert cad_mesh.least_reach(prepared, "body3", [tags, tags, set()]) == math.inf
    assert out["time_s"] == math.ceil((plain if reach > 3.5 else large) * 10 - 1e-9) / 10, out
    # the run is refused or accepted as before, and its other figures are those of the count
    assert out["memory_mb"] == math.ceil(cad_limits.expected_memory_mb(kinds, *cad_limits.before_meshing(count), steps, once=True))
