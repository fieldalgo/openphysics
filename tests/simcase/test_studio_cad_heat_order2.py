# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Second-order elements in the CAD steady heat run (cad_document_v16.md section 28) on hand-built PLCs
(tests/simcase/lib/cad_plc_v2.py), with the worker's --plc replay replaced by them, as in
test_studio_cad_heat_v6.py.

Expected values are closed forms. A uniform source between two fixed faces gives a temperature quadratic in z,
which the ten-node space holds exactly, so every node, vertex and edge, takes it to the solver's precision (HO1);
a field linear in each layer is exact at order 1 and order 2 alike, so the two runs agree at the vertices and in
every rate (HO2). An order 1 run with "element_order": 1 written is the run without it (HO5)."""
import base64
import copy
import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent / "lib"))
from cad_plc_v2 import single_box, stacked  # noqa: E402

from simcase.studio import cad_heat, cad_mesh  # noqa: E402

TIGHT = 1e-9


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture
def plc(monkeypatch):
    """Replace the worker's replay by a hand-built reply; each test sets ``plc.solid``."""
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Compiled meshloom kernel required")
    pytest.importorskip("galerkin")

    class Holder:
        solid = None
    holder = Holder()
    monkeypatch.setattr(cad_mesh.cad_replay, "replay", lambda doc, for_mesh=False, **kw: copy.deepcopy(holder.solid))
    cad_mesh._cache.clear()
    return holder


def doc6(materials, bodies, conditions, interfaces=()):
    return dict(format="openphysics-cad", version=6, name="Part", unit="mm", next_id=30, workplanes=[], commands=[],
                materials=[dict(id=m, name=m, thermal_conductivity=k) for m, k in materials.items()],
                bodies=bodies, interfaces=list(interfaces), conditions=conditions)


def cond(i, kind, faces, **values):
    return dict(id=f"bc{i}", kind=kind, **values, faces=faces, unresolved=[])


def run(doc, h=1.0, **kw):
    return cad_heat.run(doc, h_mm=h, jobs=Jobs(), **kw)


def unpack(text, dtype):
    return np.frombuffer(base64.b64decode(text), dtype=dtype)


def every_node(field):
    """Each node of the ten-node mesh, the N vertices then the edge midpoints in ``quadratic_edges`` order, with
    its temperature."""
    vertices = unpack(field["nodes_m"], "<f8").reshape(-1, 3)
    edges = unpack(field["quadratic_edges"], "<u4").reshape(-1, 2)
    points = np.concatenate([vertices, vertices[edges].mean(axis=1)])
    return points, unpack(field["temperature_k"], "<f8")


def slab_with_source():
    """10 x 10 x 5 mm, k = 4 W/(m K), 1e6 W/m³, its bottom and top held at 300 K, the sides insulated."""
    return doc6({"m": 4}, [dict(body="A", material="m", heat_source_density=1e6)],
                [cond(1, "fixed_temperature", ["A/box/bottom", "A/box/top"], kelvin=300)])


def test_ho1_a_uniform_source_is_exact_at_every_node(plc):
    plc.solid = single_box()
    reply = run(slab_with_source(), h=2.0, element_order=2)
    assert reply["ok"], reply
    record = reply["record"]
    points, T = every_node(record["field"])
    z, q, k, L = points[:, 2], 1e6, 4.0, 0.005
    exact = 300 + q * z * (L - z) / (2 * k)
    rise = q * L ** 2 / (8 * k)
    assert len(T) == len(points)
    assert np.abs(T - exact).max() < TIGHT * rise
    v = record["values"]
    generated = q * 500e-9
    assert v["bodies"]["A"]["generated_w"] == pytest.approx(generated, rel=TIGHT)
    # the exact field leaves half through each held face, which order 1 gives only to its discretization
    assert v["outward_w"]["A/box/bottom"] == pytest.approx(generated / 2, rel=1e-9)
    assert v["outward_w"]["A/box/top"] == pytest.approx(generated / 2, rel=1e-9)
    assert abs(v["balance_w"]) < TIGHT * generated
    # the largest temperature is over every node, and never above the exact peak
    assert v["bodies"]["A"]["maximum_k"] == pytest.approx(T.max(), rel=0, abs=0)
    assert v["bodies"]["A"]["maximum_k"] <= 300 + rise * (1 + TIGHT)


def test_ho2_a_linear_field_is_the_same_at_order_1_and_2(plc):
    plc.solid = stacked(top_lo=(0, 0), top_hi=(10, 10), side=False)
    doc = doc6({"steel": 10, "ins": 1}, [dict(body="A", material="steel"), dict(body="B", material="ins")],
               [cond(1, "fixed_temperature", ["A/box/bottom"], kelvin=300),
                cond(2, "convection", ["B/box/top"], coefficient=50.0, ambient_kelvin=400.0)])
    one, two = run(doc), run(doc, element_order=2)
    assert one["ok"] and two["ok"], (one, two)
    a, b = one["record"], two["record"]
    n = len(unpack(a["field"]["nodes_m"], "<f8")) // 3
    T1, T2 = unpack(a["field"]["temperature_k"], "<f8"), unpack(b["field"]["temperature_k"], "<f8")
    assert len(T1) == n and len(T2) > n
    rise = float(T1.max() - T1.min())
    assert np.abs(T2[:n] - T1).max() < TIGHT * rise
    for key in ("outward_w", "conditions_w"):
        assert b["values"][key] == pytest.approx(a["values"][key], rel=TIGHT, abs=TIGHT * 1e-2)
    assert b["values"]["interfaces"]["~A|B"]["w"] == pytest.approx(a["values"]["interfaces"]["~A|B"]["w"], rel=TIGHT)
    # the series closed form: 100 K across 1/h + the two layers, through 1 cm²
    rate = 100 / (1 / 50 + 0.005 / 10 + 0.003 / 1) * 1e-4
    assert b["values"]["outward_w"]["A/box/bottom"] == pytest.approx(rate, rel=TIGHT)


def test_ho2_a_separated_pair_passes_no_heat_at_order_2(plc):
    plc.solid = stacked(top_lo=(0, 0), top_hi=(10, 10), side=False)
    doc = doc6({"steel": 10, "ins": 1}, [dict(body="A", material="steel"), dict(body="B", material="ins")],
               [cond(1, "fixed_temperature", ["A/box/bottom"], kelvin=300),
                cond(2, "fixed_temperature", ["B/box/top"], kelvin=400)],
               interfaces=[dict(bodies=["A", "B"], state="separated")])
    v = run(doc, element_order=2)["record"]["values"]
    assert v["interfaces"]["~A|B"] == dict(w=0.0, area_mm2=100.0, state="separated")
    assert v["bodies"]["A"]["maximum_k"] == pytest.approx(300, rel=TIGHT)
    assert v["bodies"]["B"]["minimum_k"] == pytest.approx(400, rel=TIGHT)


def test_ho5_order_1_written_is_the_run_without_the_key(plc):
    plc.solid = single_box()
    doc = slab_with_source()
    plain, written = run(doc)["record"], run(doc, element_order=1)["record"]
    drop = lambda r: {k: v for k, v in r.items() if k not in ("run", "measured")}
    assert json.dumps(drop(written), sort_keys=False) == json.dumps(drop(plain), sort_keys=False)
    assert "element_order" not in plain["mesh"] and "quadratic_edges" not in plain["field"]
    assert "solver" not in plain


def test_an_order_2_record_keeps_its_kind_and_adds_the_keys_of_section_28_4(plc):
    plc.solid = single_box()
    doc = slab_with_source()
    one, two = run(doc, h=2.0)["record"], run(doc, h=2.0, element_order=2)["record"]
    assert two["result"] == one["result"] == "cad-steady-heat-v4"
    assert two["settings"] == one["settings"]
    assert two["mesh"]["element_order"] == 2
    edges = unpack(two["field"]["quadratic_edges"], "<u4").reshape(-1, 2)
    assert two["mesh"]["quadratic_nodes"] == len(edges) > 0
    assert list(two["mesh"])[-2:] == ["element_order", "quadratic_nodes"]
    # the linear mesh's nodes, tetrahedra and surface stay order 1's; the temperatures hold every node
    for key in ("nodes_m", "tetrahedra", "regions", "region_names", "boundary_faces"):
        assert two["field"][key] == one["field"][key]
    n = len(unpack(two["field"]["nodes_m"], "<f8")) // 3
    assert len(unpack(two["field"]["temperature_k"], "<f8")) == n + len(edges)
    assert list(two["field"])[-1] == "quadratic_edges"
    assert len(unpack(two["surface"]["temperature"], "<f4")) == len(unpack(one["surface"]["temperature"], "<f4"))
    assert list(two["values"]) == list(one["values"])
    assert set(two["values"]["bodies"]["A"]) == set(one["values"]["bodies"]["A"])


@pytest.mark.parametrize("value, code", [("2", "CAD_SCHEMA"), (2.0, "CAD_SCHEMA"), (True, "CAD_SCHEMA"),
                                         (None, "CAD_SCHEMA"), (0, "CAD_RANGE"), (3, "CAD_RANGE")])
def test_the_key_is_the_whole_number_1_or_2(plc, value, code):
    plc.solid = single_box()
    reply = run(slab_with_source(), element_order=value)
    assert reply["ok"] is False and reply["code"] == code and reply["path"] == "/element_order", reply


def client():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import app
    return TestClient(app)


def job(c, **body):
    """A run through POST /api/model3d/cad/runs, polled to its end."""
    import time
    started = c.post("/api/model3d/cad/runs", json=body).json()
    if not started.get("ok"):
        return started
    while True:
        view = c.get(f"/api/model3d/cad/runs/{started['run']}").json()
        if view.get("status") != "running":
            return view
        time.sleep(0.02)


def test_the_synchronous_and_the_job_route_take_the_key(plc):
    plc.solid = single_box()
    c, doc = client(), slab_with_source()
    reply = c.post("/api/model3d/cad/heat", json=dict(doc=doc, h_mm=2, element_order=2)).json()
    assert reply["ok"], reply
    assert reply["record"]["mesh"]["element_order"] == 2
    view = job(c, doc=doc, h_mm=2, element_order=2)
    assert view["status"] == "done", view
    assert view["record"]["mesh"]["element_order"] == 2
    assert view["record"]["field"]["temperature_k"] == reply["record"]["field"]["temperature_k"]
    refused = c.post("/api/model3d/cad/heat", json=dict(doc=doc, h_mm=2, element_order=3)).json()
    assert (refused["code"], refused["path"]) == ("CAD_RANGE", "/element_order")
    refused = job(c, doc=doc, h_mm=2, element_order="2")
    assert (refused["code"], refused["path"]) == ("CAD_SCHEMA", "/element_order")


def doc12(studies):
    doc = slab_with_source()
    return dict(doc, version=12, studies=studies)


def test_a_study_run_refuses_the_run_key_and_a_sweep_of_steady_runs_takes_it(plc):
    plc.solid = single_box()
    c = client()
    transient = dict(id="st1", name="Warm", kind="transient_heat", initial_kelvin=300,
                     time=dict(end_s=1.0, steps=2))
    refused = job(c, doc=doc12([transient]), study="st1", h_mm=2, element_order=2)
    assert (refused.get("code"), refused.get("path")) == ("CAD_SCHEMA", "/element_order"), refused
    sweep = dict(id="st2", name="Sweep", kind="sweep",
                 parameter=dict(kind="material", material="m", key="thermal_conductivity"), values=[4, 8])
    view = job(c, doc=doc12([sweep]), study="st2", h_mm=2, element_order=2)
    assert view["status"] == "done", view
    points = view["record"]["values"]["points"]
    assert [p["status"] for p in points] == ["done", "done"], points
    for point, k in zip(points, (4, 8)):
        summary = dict(point["summary"])
        # each point is an order 2 run, its summary's first pair the order (section 28.4)
        assert point["summary"][0] == ["element_order", 2]
        # never above the exact peak q L² / (8 k) of either conductivity
        assert summary["bodies/A/maximum_k"] <= 300 + 1e6 * 0.005 ** 2 / (8 * k) * (1 + TIGHT)


def test_the_summary_echoes_order_2_first_in_python_and_studio(plc, tmp_path):
    import subprocess
    from simcase.studio import cad_sweep
    plc.solid = single_box()
    one, two = run(slab_with_source(), h=2.0)["record"], run(slab_with_source(), h=2.0, element_order=2)["record"]
    assert cad_sweep.record_summary(two)[0] == ["element_order", 2]
    assert cad_sweep.record_summary(one)[0][0] != "element_order"
    module = Path(__file__).parents[2] / "packages/simcase/src/simcase/studio/static/workspace-cad-summary.mjs"
    script = tmp_path / "summary.mjs"
    script.write_text(f"import {{cadRecordSummary}} from {json.dumps(module.as_uri())};\n"
                      "let text='';for await (const c of process.stdin) text+=c;\n"
                      "process.stdout.write(JSON.stringify(JSON.parse(text).map(cadRecordSummary)));\n")
    node = pytest.importorskip("shutil").which("node")
    if node is None:
        pytest.skip("Node.js required for Studio's summary")
    out = subprocess.run([node, str(script)], input=json.dumps([one, two]), capture_output=True, text=True, check=True)
    js_one, js_two = json.loads(out.stdout)
    assert js_two[0] == ["element_order", 2] and js_one[0][0] != "element_order"
    assert js_two == cad_sweep.record_summary(two)


def test_the_estimate_takes_the_order_2_lines_of_section_28_5(plc):
    import math
    from simcase.studio import cad_limits, cad_mesh as mesh_module, cad_study
    plc.solid = single_box()
    doc = slab_with_source()
    one, two = cad_study.estimate(doc, h_mm=1.0), cad_study.estimate(doc, h_mm=1.0, element_order=2)
    assert one["ok"] and two["ok"], (one, two)
    assert "element_order" not in one and two["element_order"] == 2 and two["quadratic_nodes"] > two["nodes"]
    assert two["tetrahedra"] == one["tetrahedra"] and two["nodes"] == one["nodes"]
    tetrahedra = two["tetrahedra"]
    # 190 MB plus 6.7 MB per 1000 tetrahedra (rounded up, from the unrounded count); order 1's line is not changed
    assert two["memory_mb"] in (math.ceil(190 + 6.7 * tetrahedra / 1000 - 6.7 / 1000), math.ceil(190 + 6.7 * tetrahedra / 1000))
    assert one["memory_mb"] == cad_study.estimate(doc, h_mm=1.0, element_order=1)["memory_mb"]
    assert two["time_s"] > one["time_s"]
    # the heat run's element limit (section 24), not the structure's; no limit of unknowns (section 15.6)
    assert two["limits"] == one["limits"] and "unknowns" not in two["limits"] and "unknowns" not in two
    assert two["limits"]["tetrahedra"] == mesh_module.element_limits(cad_limits.solve_kinds(None))[1]
    # a thermo_structural study's own heat keeps its line
    assert cad_limits.SLOPES_P2["steady_heat_p2"] == 20.759 and cad_limits.SLOPES_P2["heat_run_order2"] == 6.7
    assert cad_study.estimate(doc, h_mm=1.0, element_order=3)["code"] == "CAD_RANGE"
    sweep = dict(id="st2", name="Sweep", kind="sweep",
                 parameter=dict(kind="material", material="m", key="thermal_conductivity"), values=[4, 8])
    points = cad_study.estimate(doc12([sweep]), study="st2", h_mm=1.0, element_order=2)["points"]
    assert [p["element_order"] for p in points] == [2, 2]
    transient = dict(id="st1", name="Warm", kind="transient_heat", initial_kelvin=300, time=dict(end_s=1.0, steps=2))
    refused = cad_study.estimate(doc12([transient]), study="st1", h_mm=1.0, element_order=2)
    assert (refused["code"], refused["path"]) == ("CAD_SCHEMA", "/element_order")


def test_every_measured_order_2_heat_run_is_within_0_90_of_its_line():
    """Section 28.5 by section 15.6's rule: every measured run at most 0.90 of 190 MB + 6.7 MB per 1000 tetrahedra, and
    its order 2 solve within 0.75 s per 1000 tetrahedra, the part of the time line the order 2 solve adds."""
    from simcase.studio import cad_limits
    data = json.loads((Path(__file__).parent / "data" / "cad_memory_heat_run_order2.json").read_text())
    assert len(data["runs"]) == 13           # 11 before the line was chosen, two near the 900,000 limit after it
    for r in data["runs"]:
        line = cad_limits.memory_mb(["heat_run_order2"], r["tetrahedra"], 0.2 * r["tetrahedra"])
        assert line == pytest.approx(190 + 6.7 * r["tetrahedra"] / 1000, rel=1e-12)
        assert r["peak_mb"] <= 0.90 * line, r
        assert r["order2_s"] <= 0.75 * r["tetrahedra"] / 1000, r
        if "wall_s" in r:
            assert r["wall_s"] <= cad_limits.time_s(["heat_run_order2"], r["tetrahedra"]), r
    # the order 1 run's slope plus the order 2 solve's 0.75, rounded up at the second decimal
    import math
    assert cad_limits.TIME_SLOPES_P2["heat_run_order2"] == math.ceil((cad_limits.TIME_SLOPES["steady_heat"] + 0.75) * 100) / 100
