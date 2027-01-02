# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A buckling study run end to end (cad_document_v17.md section 17): the document through the CAD worker, meshing, the
order 2 prestress, the buckling solve, the record cad-buckling-v1, its warnings, summary and export, and the refusals of
section 17.8.

The part is the fixture plate of cad_v17_modes.json drawn 200 mm long: a column about 20 x 10 mm, held on its start face
(bc11) and pressed by 1 MPa on its end face (bc12). Criteria, fixed before the first run: the record's keys are section
17.7's, in its order; its prestress is the structural record of the same study to 10^-9 of each value's scale; the factors
rise, their residuals are at most 10^-6 and each factor's stress is the largest prestress stress times it; each shape's
largest displacement magnitude is 1 and its largest component positive; the warnings and refusals are section 17.6's and
17.8's, with their params. No value of the column is held to a closed form here (the section is not a rectangle): the
cases of section 17.12 do that.

These tests need the CAD worker; without it they are skipped, not passed."""
import base64
import copy
import json
import math
from pathlib import Path

import numpy as np
import pytest

import cad_worker
from simcase import export
from simcase.studio import cad_study, cad_sweep
from test_studio_cad_order2_limits import Jobs

HERE = Path(__file__).parent
BASE = json.loads((HERE / "cad_v17_modes.json").read_text(encoding="utf-8"))["base"]


@pytest.fixture(scope="module", autouse=True)
def worker():
    if not cad_worker.worker_path():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def document(kind="buckling", pressure_pa=1e6, yield_pa=None, study=None, conditions=None):
    doc = copy.deepcopy(BASE)
    doc["commands"][1]["depth"] = 200.0
    doc["conditions"] = [dict(c, pa=pressure_pa) if c["kind"] == "pressure" else c
                         for c in doc["conditions"] if c["kind"] in ("fixed", "pressure")]
    if conditions is not None:
        doc["conditions"] = conditions(doc["conditions"])
    if yield_pa is not None:
        doc["materials"][0]["yield_strength"] = yield_pa
    doc["studies"] = [study or (dict(id="study7", name="Buckling", kind="buckling", count=3, element_order=2)
                                if kind == "buckling" else dict(id="study7", name="Load", kind=kind, element_order=2))]
    return doc


def checked_of(doc, h=5.0):
    return cad_study.check(doc, "study7", h, None)


def run(doc, h=5.0):
    checked = checked_of(doc, h)
    assert "refusal" not in checked, checked
    meshed = cad_study.mesh_run(checked, Jobs())
    assert "refusal" not in meshed, meshed
    solved = cad_study.solve(meshed["volume"], meshed["inputs"])
    if "refused" in solved:
        return solved
    record = cad_study.record("0" * 32, doc, checked["study"], meshed["built"], solved, checked["prepared"]["solid"],
                              meshed["meshes"])
    return json.loads(json.dumps(record))


@pytest.fixture(scope="module")
def records():
    return dict(plain=run(document()), yielding=run(document(yield_pa=50e6)), structural=run(document("structural")))


def unpacked(text, dtype, width=None):
    out = np.frombuffer(base64.b64decode(text), dtype=dtype)
    return out.reshape(-1, width) if width else out


def close(a, b, where=""):
    """``a`` equals ``b`` to 10^-9 of each value's scale (a number's own size, at least 1)."""
    if isinstance(a, dict):
        assert list(a) == list(b), where
        for k in a:
            close(a[k], b[k], f"{where}/{k}")
    elif isinstance(a, list):
        assert len(a) == len(b), where
        for i, (x, y) in enumerate(zip(a, b)):
            close(x, y, f"{where}/{i}")
    elif isinstance(a, float) or isinstance(b, float):
        assert abs(a - b) <= 1e-9 * max(1.0, abs(a), abs(b)), (where, a, b)
    else:
        assert a == b, (where, a, b)


def test_the_record_s_keys(records):
    r = records["plain"]
    assert r["result"] == "cad-buckling-v1"
    assert list(r) == ["result", "run", "document", "study", "settings", "mesh_key", "mesh", "versions",
                       "held_edge_maxima", "values", "maps", "field", "surface"]
    assert r["maps"] == "kept" and "solver" not in r
    assert list(r["values"]) == ["factors", "bodies", "prestress"]
    assert [list(f) for f in r["values"]["factors"]] == [["load_factor", "relative_residual", "stress_at_factor_pa"]] * 3
    assert list(r["values"]["bodies"]["body3"]) == ["volume_mm3", "material", "max_von_mises_pa", "stress_at_factor_1_pa",
                                                    "yield_strength_pa"]
    assert list(r["field"]) == ["nodes_m", "tetrahedra", "regions", "region_names", "boundary_faces", "displacement_m",
                                "von_mises_pa", "principal_stress_pa", "nodal_stress", "buckling_shapes",
                                "quadratic_edges"]
    assert list(r["surface"])[-1] == "buckling_shapes"
    assert r["mesh"]["element_order"] == 2


def test_the_prestress_is_the_structural_record(records):
    r, s = records["plain"], records["structural"]
    close(r["values"]["prestress"], s["values"], "prestress")
    assert r["held_edge_maxima"] == s["held_edge_maxima"]
    for key in ("displacement_m", "von_mises_pa", "principal_stress_pa", "nodal_stress", "quadratic_edges"):
        a, b = (unpacked(x[key], "<f8" if key != "quadratic_edges" else "<u4") if isinstance(x[key], str) else x[key]
                for x in (r["field"], s["field"]))
        if isinstance(a, np.ndarray):
            assert np.allclose(a, b, rtol=1e-9, atol=1e-9 * float(np.abs(b).max() or 1.0)), key
    assert [k for k in s["surface"]] == [k for k in r["surface"] if k != "buckling_shapes"]


def test_the_factors_and_their_stresses(records):
    v = records["plain"]["values"]
    factors = [f["load_factor"] for f in v["factors"]]
    assert all(math.isfinite(f) and f > 0 for f in factors) and factors == sorted(factors)
    assert all(f["relative_residual"] <= 1e-6 for f in v["factors"])
    largest = v["bodies"]["body3"]["max_von_mises_pa"]
    assert largest == v["prestress"]["bodies"]["body3"]["max_von_mises_pa"]
    for f in v["factors"]:
        assert f["stress_at_factor_pa"] == pytest.approx(largest * f["load_factor"], rel=1e-15)
    body = v["bodies"]["body3"]
    assert body["stress_at_factor_1_pa"] == v["factors"][0]["stress_at_factor_pa"]
    assert body["yield_strength_pa"] is None and body["material"] == "mat10"
    assert "warnings" not in v


def test_each_shape_is_scaled_and_signed(records):
    r = records["plain"]
    for packed in r["field"]["buckling_shapes"]:
        phi = unpacked(packed, "<f8", 3)
        assert np.linalg.norm(phi, axis=1).max() == pytest.approx(1.0, abs=1e-12)
        flat = phi.ravel()
        top = int(np.flatnonzero(np.abs(flat) == np.abs(flat).max())[0])
        assert flat[top] > 0
    # every node of the ten-node mesh, vertices and edge nodes, as the prestress's displacement
    nodes = len(unpacked(r["field"]["displacement_m"], "<f8", 3))
    assert nodes == r["mesh"]["nodes"] + r["mesh"]["quadratic_nodes"]
    assert all(len(unpacked(p, "<f8", 3)) == nodes for p in r["field"]["buckling_shapes"])


def test_the_yield_warning_names_the_place_and_the_clamped_edge(records):
    v = records["yielding"]["values"]
    assert [w["code"] for w in v["warnings"]] == ["W-BUCKLING-ABOVE-YIELD"]
    w = v["warnings"][0]
    (entry,) = w["params"]["bodies"]
    assert list(entry) == ["body", "material", "stress_pa", "yield_strength_pa", "at_mm", "held_by"]
    assert entry["body"] == "body3" and entry["yield_strength_pa"] == 50e6
    assert entry["stress_pa"] == v["bodies"]["body3"]["stress_at_factor_1_pa"] > 50e6
    assert entry["at_mm"] == v["prestress"]["bodies"]["body3"]["max_von_mises_nodal_at_mm"]
    assert entry["held_by"] == ["bc11"]
    assert "which may sit at a sharp corner or a clamped edge" in w["message"]
    assert "at the edge of the face that bc11 hold" in w["message"]
    assert v["bodies"]["body3"]["yield_strength_pa"] == 50e6


def test_a_load_above_the_buckling_load_warns():
    """1,000 MPa on a column that buckles near 103 MPa: the first factor is about 0.1, below 1."""
    v = run(document(pressure_pa=1e9))["values"]
    codes = [w["code"] for w in v.get("warnings", [])]
    assert codes[0] == "W-BUCKLING-BELOW-LOAD"
    assert v["warnings"][0]["params"] == {"factor": v["factors"][0]["load_factor"]} and v["factors"][0]["load_factor"] < 1


def test_the_summary_and_the_export(records, tmp_path):
    r = records["plain"]
    names = [n for n, _ in cad_sweep.record_summary(r)]
    assert names == ["element_order", "factor_1", "factor_2", "factor_3", "stress_at_factor_1_pa"]
    path = tmp_path / "buckling.vtu"
    export.export_cad_record(r, path, time_index=-1)
    import meshio
    m = meshio.read(path)
    assert {"buckling_1", "buckling_2", "buckling_3", "displacement"} <= set(m.point_data)


@pytest.mark.parametrize("change, reason, params", [
    (lambda d: d["studies"][0].pop("element_order"), "buckling_order", {"element_order": 1}),
    (lambda d: d["studies"][0].update(element_order=1), "buckling_order", {"element_order": 1}),
    (lambda d: d.update(conditions=[dict(id=c["id"], kind="displacement", dx=0.0, dy=0.0, dz=0.1, faces=c["faces"],
                                         unresolved=[]) if c["kind"] == "fixed" else c for c in d["conditions"]]),
     "buckling_displacement", {"conditions": ["bc11"]}),
    (lambda d: d.update(conditions=[c for c in d["conditions"] if c["kind"] != "pressure"]), "buckling_no_load", {}),
], ids=["no element order", "element order 1", "a displacement of 0.1 mm", "no load"])
def test_the_refusals_before_meshing(change, reason, params):
    doc = document()
    change(doc)
    refusal = checked_of(doc).get("refusal")
    assert refusal is not None and refusal["code"] == "CAD_STRUCTURE", refusal
    assert refusal["params"] == {"reason": reason, **params}, refusal


def test_the_order_refusal_comes_before_the_displacement_one():
    doc = document()
    doc["studies"][0]["element_order"] = 1
    doc["conditions"] = [dict(id=c["id"], kind="displacement", dx=0.0, dy=0.0, dz=0.1, faces=c["faces"], unresolved=[])
                         if c["kind"] == "fixed" else c for c in doc["conditions"]]
    assert checked_of(doc)["refusal"]["params"]["reason"] == "buckling_order"


def test_a_pulled_column_is_refused_with_the_words_for_both_causes():
    refused = run(document(pressure_pa=-1e6))
    assert refused["code"] == "CAD_STRUCTURE" and refused["params"]["reason"] == "buckling_none", refused
    assert set(refused["params"]) == {"reason", "limit"} and refused["params"]["limit"] > 0
    assert "If the loads are meant to press the part, reverse them." in refused["refused"]


def test_the_estimate_answers_as_for_modes_with_buckling_s_own_figures():
    """Section 17.10: the keys of a modes study's estimate, from the model buckling_p2."""
    from simcase.studio import cad_limits
    doc = document()
    mine = cad_study.estimate(doc, "study7", 5.0)
    modes = cad_study.estimate(dict(doc, studies=[dict(id="study7", name="M", kind="modes", count=3, element_order=2)]),
                               "study7", 5.0)
    assert mine["ok"] and modes["ok"]
    assert list(mine) == list(modes)
    assert mine["tetrahedra"] == modes["tetrahedra"]
    assert cad_limits.solve_kinds(doc["studies"][0], None) == ["buckling_p2"]
    # the advice is buckling's line at the expected tetrahedra, not the modes one
    assert mine["memory_advice_mb"] == math.ceil(cad_limits.path_mb("buckling_p2", mine["tetrahedra"], mine["nodes"]))
    assert mine["memory_advice_mb"] != modes["memory_advice_mb"]



@pytest.mark.parametrize("used", ["amg", "diagonal"])
def test_buckling_s_time_is_the_order_2_structure_s_and_its_search(monkeypatch, used):
    """Section 17.10: the time of a buckling study is the order 2 structure's line (its prestress, with the structure's
    own preconditioner) and the search's, both at 1.2 times the expected tetrahedra."""
    from simcase.studio import cad_limits, cad_structure_p2
    monkeypatch.setattr(cad_structure_p2, "preconditioner", lambda: used)
    mine = cad_study.estimate(document(), "study7", 5.0)
    counted = mine["counted"]
    structure = cad_limits.expected_time_s(["structural_p2"], counted, once=True)
    search = cad_limits.BUCKLING_SEARCH_SLOPE * cad_limits.TIME_FACTOR * counted / 1000.0
    assert mine["time_s"] == math.ceil((structure + search) * 10 - 1e-9) / 10
    assert mine["time_margin"] == cad_limits.TIME_FACTOR


def test_the_search_s_slope_is_above_every_measured_search():
    """Section 17.10: the search's slope is the largest search s per 1000 tetrahedra of the nine measured runs, rounded
    up at the third decimal, so that every run's search is at or below its line."""
    from simcase.studio import cad_limits
    runs = json.loads((Path(__file__).parent / "data" / "cad_buckling_phases.json").read_text())["runs"]
    assert len(runs) == 9 and min(r["tetrahedra"] for r in runs) > 5000
    largest = max(r["search_s"] / r["tetrahedra"] * 1000.0 for r in runs)
    assert cad_limits.BUCKLING_SEARCH_SLOPE == math.ceil(largest * 1000) / 1000
    assert all(r["search_s"] <= cad_limits.BUCKLING_SEARCH_SLOPE * r["tetrahedra"] / 1000.0 for r in runs)


URL = "/api/model3d/cad/runs"


@pytest.fixture
def client():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import app, cad_mesh, model3d_api
    cad_mesh._cache.clear()
    model3d_api._cad_runs.clear()
    return TestClient(app)


@pytest.mark.parametrize("which", ["plain", "yielding"])
def test_the_job_route_answers_the_record_of_a_run(client, records, which):
    """The route reads the document's numbers as it reads them (a yield strength included) and keys the run for reuse."""
    import time
    doc = document() if which == "plain" else document(yield_pa=50e6)
    reply = client.post(URL, json={"doc": doc, "study": "study7", "h_mm": 5.0}).json()
    assert reply["ok"], reply
    end = time.monotonic() + 300
    while time.monotonic() < end:
        final = client.get(f"{URL}/{reply['run']}").json()
        if final["status"] in ("done", "refused", "cancelled"):
            break
        time.sleep(0.05)
    assert final["status"] == "done", final
    assert final["record"]["result"] == "cad-buckling-v1"
    assert final["record"]["values"] == records[which]["values"]
    assert final["record"]["field"]["buckling_shapes"] == records[which]["field"]["buckling_shapes"]


@pytest.mark.parametrize("words, reason, params", [
    ("only 2 positive load factor(s) found, fewer than mode_count = 4", "buckling_count", {"count": 4, "found": 2}),
    ("no positive load factor up to 2e+05, the load at which the prestress reaches Young's modulus: x", "buckling_none",
     {"limit": 2e5}),
    ("the prestress is zero: there is no buckling load", "buckling_no_load", {}),
    ("buckling eigenpair residual exceeds 1e-6; check supports", "buckling", {}),
], ids=["fewer factors", "none below the limit", "loads that cancel", "a residual"])
def test_the_engine_s_refusals_are_read_by_their_words(words, reason, params):
    """Section 17.8: galerkin's ValueError words (tests/galerkin/test_buckling3d.py holds them) become the run's reasons;
    buckling_count is rare on real parts, so it is held here."""
    from simcase.studio import cad_buckling
    refusal = cad_buckling._engine_refusal(ValueError(words), 4, 1000)
    assert refusal["code"] == "CAD_STRUCTURE" and refusal["params"] == {"reason": reason, **params}, refusal


def _finish(client, reply, seconds=600):
    import time
    assert reply["ok"], reply
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        final = client.get(f"{URL}/{reply['run']}").json()
        if final["status"] in ("done", "refused", "cancelled"):
            return final
        time.sleep(0.05)
    raise AssertionError(final)


@pytest.mark.parametrize("yield_pa", [4.1e6, 5e7], ids=["4.1e6", "5e7"])
def test_the_route_reads_a_yield_strength_and_keys_the_run(client, yield_pa):
    """The route reads JSON numbers as decimals; the yield strength reaches the inputs, and the run's reuse key, as a
    plain number (a decimal there failed the key's JSON)."""
    final = _finish(client, client.post(URL, json={"doc": document(yield_pa=yield_pa), "study": "study7",
                                                   "h_mm": 5.0}).json())
    assert final["status"] == "done", final
    values = final["record"]["values"]
    assert values["bodies"]["body3"]["yield_strength_pa"] == yield_pa
    (warning,) = [w for w in values["warnings"] if w["code"] == "W-BUCKLING-ABOVE-YIELD"]
    assert warning["params"]["bodies"][0]["yield_strength_pa"] == yield_pa


def test_a_sweep_of_a_buckling_study_with_a_yield_strength_runs_through_the_route(client):
    doc = document(yield_pa=4.1e6)
    doc["studies"].append({"id": "study98", "name": "Stiffness", "kind": "sweep", "study": "study7",
                           "parameter": {"kind": "material", "material": "mat10", "key": "young_modulus"},
                           "values": [1.9e11, 2.1e11]})
    final = _finish(client, client.post(URL, json={"doc": doc, "study": "study98", "h_mm": 5.0}).json())
    assert final["status"] == "done", final
    points = final["record"]["values"]["points"]
    assert [p["status"] for p in points] == ["done", "done"], points
    first = [dict(p["summary"])["factor_1"] for p in points]
    assert first[1] / first[0] == pytest.approx(2.1 / 1.9, rel=1e-9)          # the factor is linear in E


def test_a_young_modulus_table_is_refused_as_section_17_3_says():
    doc = document()
    doc["materials"][0]["young_modulus"] = {"kelvin": [293.15, 500.0], "values": [2e11, 1.8e11]}
    refusal = checked_of(doc)["refusal"]
    assert (refusal["code"], refusal["params"]["reason"]) == ("CAD_MATERIAL_RANGE", "no_temperature"), refusal


def test_a_load_of_zero_is_no_load_before_meshing():
    refusal = checked_of(document(pressure_pa=0.0))["refusal"]
    assert refusal["params"] == {"reason": "buckling_no_load"}, refusal


def test_the_order_refusal_says_section_17_4_s_words():
    doc = document()
    doc["studies"][0]["element_order"] = 1
    assert checked_of(doc)["refusal"]["refused"] == (
        "Buckling is solved with second-order elements only: first-order elements are far too stiff in bending, so their "
        "buckling loads are too high, by 4 % to more than four times on slender and thin parts. Set the element order to 2.")


def test_the_unknowns_limit_does_not_advise_order_1_for_buckling():
    from simcase.studio import cad_limits
    refusal = cad_limits.after_meshing_refusal(["buckling_p2"], 1000, 200_000, edges=200_000)
    assert refusal["params"]["reason"] == "unknowns" and "element order 1" not in refusal["refused"]
    other = cad_limits.after_meshing_refusal(["structural_p2"], 1000, 200_000, edges=200_000)
    assert other["refused"].endswith("use a larger mesh size or element order 1.")


def _cube(h):
    doc = document()
    sketch = doc["commands"][0]
    for c in sketch["constraints"]:
        if c["id"] in ("width", "height"):
            c["value"] = 20.0
    sketch["points"] = [{"id": "a", "xy": [0.01, -0.01]}, {"id": "b", "xy": [20.01, 0.01]}, {"id": "c", "xy": [19.99, 20.01]},
                        {"id": "d", "xy": [-0.01, 19.99]}]
    doc["commands"][1]["depth"] = 20.0
    return doc


def test_buckling_s_own_bytes_let_a_cube_that_fits_run(monkeypatch):
    """Section 17.10: a 20 mm cube at 2 mm peaks at about 534 MB from 151 MB held in a fresh study child (measured). The
    count is made before the prestress with buckling's own 10.6 bytes per counted entry, so under 560 MB it runs (the
    count after the prestress with modes' 13.4 bytes gave 642 MB and refused it)."""
    from simcase.studio import cad_fill, cad_limits, cad_memory
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, "560")
    monkeypatch.setattr(cad_memory, "resident_mb", lambda: 151.0)
    seen, original = [], cad_fill.modes_check
    monkeypatch.setattr(cad_fill, "modes_check", lambda *a, **k: seen.append((a, k)) or original(*a, **k))
    solved = run(_cube(2.0), h=2.0)
    assert "refused" not in solved, solved
    (args, kwargs), = seen
    assert args[4] == cad_fill.BUCKLING_LOW_BYTES == 10.6 and kwargs == {"headroom": True}


def test_a_part_that_cannot_fit_is_refused_before_the_prestress(monkeypatch):
    from simcase.studio import cad_limits, cad_memory, cad_structure_p2
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, "560")
    monkeypatch.setattr(cad_memory, "resident_mb", lambda: 400.0)
    monkeypatch.setattr(cad_structure_p2, "run", lambda *a, **k: pytest.fail("the prestress was solved"))
    solved = run(_cube(2.0), h=2.0)
    assert solved["code"] == "CAD_STRUCTURE" and solved["params"]["reason"] == "buckling_memory", solved
    assert set(solved["params"]) == {"reason", "unknowns", "factor_mb", "limit_mb"}


@pytest.mark.parametrize("first", [0.99996, 0.9999999, 1 - 1e-12])
def test_a_factor_just_below_1_is_not_printed_as_1(first):
    """Section 17.6: W-BUCKLING-BELOW-LOAD's words give a factor below 1 as a number below 1."""
    import re
    from simcase.studio import cad_buckling
    (warning,) = cad_buckling.warnings_of(first, {}, {}, None)
    printed = re.findall(r"factor is ([0-9.e+-]+):", warning["message"])
    assert printed and float(printed[0]) < 1.0, warning["message"]
    assert warning["params"]["factor"] == first


@pytest.mark.parametrize("stress", [250.04e6, 250.0001e6, 250e6 * (1 + 1e-12)])
def test_a_stress_just_above_yield_is_printed_above_it(stress):
    """Section 17.6: W-BUCKLING-ABOVE-YIELD's words give the stress above the yield strength, not the same number."""
    import re
    from simcase.studio import cad_buckling
    bodies = {"b1": dict(material="steel", stress_at_factor_1_pa=stress, yield_strength_pa=250e6)}
    prestress = {"b1": dict(max_von_mises_nodal_at_mm=[1.0, 2.0, 3.0])}
    (warning,) = cad_buckling.warnings_of(2.0, bodies, prestress, None)
    printed = re.findall(r"is ([0-9,.]+) MPa against ([0-9,.]+) MPa", warning["message"])
    assert printed, warning["message"]
    shown, limit = (float(x.replace(",", "")) for x in printed[0])
    assert shown > limit == 250.0, warning["message"]


@pytest.mark.parametrize("held", [False, True])
def test_a_stress_at_a_held_edge_may_yield_and_elsewhere_yields(held):
    """Section 17.6: where the largest stress stands at a held edge (held_by), the words say the body may yield before it
    buckles; elsewhere that it yields."""
    from simcase.studio import cad_buckling
    bodies = {"b1": dict(material="steel", stress_at_factor_1_pa=300e6, yield_strength_pa=250e6)}
    prestress = {"b1": dict(max_von_mises_nodal_at_mm=[1.0, 2.0, 3.0])}
    edge = {"bodies": {"b1": {"conditions": ["fix1"]}}} if held else None
    (warning,) = cad_buckling.warnings_of(2.0, bodies, prestress, edge)
    may = "It may yield before it buckles, and the buckling factor is not its strength."
    sure = "It yields before it buckles, and the buckling factor is not its strength."
    assert (may in warning["message"]) == held and (sure in warning["message"]) != held, warning["message"]
    assert (warning["params"]["bodies"][0].get("held_by") == ["fix1"]) == held
