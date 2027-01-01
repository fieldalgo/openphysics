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
    # section 28.4: what the solve did, after the mesh; an order 1 record has none
    assert list(two)[list(two).index("mesh") + 1] == "solver" and "solver" not in one
    assert list(two["solver"]) == ["preconditioner", "iterations", "factorized"]
    assert two["solver"]["factorized"] in (True, False) and type(two["solver"]["iterations"]) is int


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
    module = Path(cad_sweep.__file__).parent / "static" / "workspace-cad-summary.mjs"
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
    counted = two["counted"]
    # 190 MB plus 6.7 MB per 1000 tetrahedra, at 1.2 times the count (section 28.5, rounded up); order 1's line is not changed
    assert two["memory_mb"] in (math.ceil(190 + 6.7 * 1.2 * (counted - 1) / 1000), math.ceil(190 + 6.7 * 1.2 * counted / 1000))
    assert two["memory_margin"] == 1.2 and "memory_margin" not in one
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


def test_every_measured_order_2_heat_run_is_within_0_90_of_its_line(monkeypatch):
    """Section 28.5 by section 15.6's rule: every measured run at most 0.90 of 190 MB + 6.7 MB per 1000 tetrahedra, and
    its order 2 solve within 0.75 s per 1000 tetrahedra. These runs iterated with the diagonal, so their time is taken
    on the line without PyAMG."""
    from simcase.studio import cad_limits, cad_structure_p2
    monkeypatch.setattr(cad_structure_p2, "preconditioner", lambda: "diagonal")
    data = json.loads((Path(__file__).parent / "data" / "cad_memory_heat_run_order2.json").read_text())
    assert len(data["runs"]) == 13           # 11 before the line was chosen, two near the 900,000 limit after it
    for r in data["runs"]:
        line = cad_limits.memory_mb(["heat_run_order2"], r["tetrahedra"], 0.2 * r["tetrahedra"])
        assert line == pytest.approx(190 + 6.7 * r["tetrahedra"] / 1000, rel=1e-12)
        assert r["peak_mb"] <= 0.90 * line, r
        assert r["order2_s"] <= 0.75 * r["tetrahedra"] / 1000, r
        if "wall_s" in r:
            assert r["wall_s"] <= cad_limits.time_s(["heat_run_order2"], r["tetrahedra"]), r
    # the whole run's slope without PyAMG, fitted on the runs alone (the next test); it was the order 1 run's slope plus
    # the order 2 solve's 0.75, 1.05, which those runs exceeded
    assert cad_limits.TIME_SLOPES_P2["heat_run_order2"] == 1.25



def test_section_28_5_the_whole_run_without_pyamg_is_within_0_97_of_its_time_line(monkeypatch):
    """Section 28.5, "The time line": the six models run alone with the diagonal iteration took at most 0.97 of 2.2 s
    + 1.25 s per 1000 tetrahedra, and the slope is above the largest (s - 2.2) per 1000 tetrahedra among them."""
    from simcase.studio import cad_limits, cad_structure_p2
    monkeypatch.setattr(cad_structure_p2, "preconditioner", lambda: "diagonal")
    data = json.loads((Path(__file__).parent / "data" / "cad_time_heat_run_order2.json").read_text())
    diagonal = [r for r in data["runs"] if r["preconditioner"] == "diagonal"]
    assert len(diagonal) == 6
    for r in diagonal:
        assert r["wall_s"] <= 0.97 * cad_limits.time_s(["heat_run_order2"], r["tetrahedra"]), r
    largest = max((r["wall_s"] - cad_limits.TIME_BASE_S) / r["tetrahedra"] * 1000 for r in diagonal if r["tetrahedra"] > 5000)
    assert largest == pytest.approx(1.205, abs=5e-4) and largest < cad_limits.TIME_SLOPES_P2["heat_run_order2"] == 1.25
    # the time warning's first count, below the element limit
    assert cad_limits.time_s(["heat_run_order2"], 718_200) < 900 < cad_limits.time_s(["heat_run_order2"], 718_300)


def test_section_28_5_the_whole_run_with_amg_is_within_its_own_time_line(monkeypatch):
    """Section 28.5, "The time line": where PyAMG loads, 2.2 s + 0.75 s per 1000 tetrahedra. The six models' AMG runs
    and the five other models of the check, chosen before they were run, each took less than their line, and the
    slope is above the largest (s - 2.2) per 1000 tetrahedra of the six."""
    from simcase.studio import cad_limits, cad_structure_p2
    monkeypatch.setattr(cad_structure_p2, "preconditioner", lambda: "amg")
    data = json.loads((Path(__file__).parent / "data" / "cad_time_heat_run_order2.json").read_text())
    fitted = [r for r in data["runs"] if r["preconditioner"] == "amg"]
    assert len(fitted) == 6 and len(data["checked"]) == 5
    assert {r["preconditioner"] for r in data["checked"]} == {"amg"}
    assert max(r["tetrahedra"] for r in data["checked"]) > 400_000
    for r in fitted + data["checked"]:
        assert r["wall_s"] < cad_limits.time_s(["heat_run_order2"], r["tetrahedra"]), r
    largest = max((r["wall_s"] - cad_limits.TIME_BASE_S) / r["tetrahedra"] * 1000 for r in fitted if r["tetrahedra"] > 5000)
    assert largest == pytest.approx(0.619, abs=5e-4) and largest < cad_limits.TIME_SLOPE_HEAT_ORDER2_AMG == 0.75
    assert cad_limits.time_s(["heat_run_order2"], 100_000) == pytest.approx(2.2 + 75.0)
    # no count under the heat run's element limit reaches the 900 s warning with AMG
    assert cad_limits.time_s(["heat_run_order2"], 900_000) < 900
    # the structure keeps its own AMG slope; order 1 heat and a study's order 2 heat keep theirs
    assert cad_limits.time_s(["structural_p2"], 100_000) == pytest.approx(2.2 + 380.1)
    assert cad_limits.time_s(["steady_heat"], 100_000) == pytest.approx(2.2 + 29.8)
    assert cad_limits.time_s(["steady_heat_p2"], 100_000) == pytest.approx(2.2 + 66.5)
    monkeypatch.setattr(cad_structure_p2, "preconditioner", lambda: "diagonal")
    assert cad_limits.time_s(["heat_run_order2"], 100_000) == pytest.approx(2.2 + 125.0)

def in_process(monkeypatch):
    """Run the heat run's solve child in this process, so that a stand-in set here reaches the solve."""
    import types
    from simcase.studio import cad_heat as heat_module, cad_replay
    real = cad_replay.run_process

    def run_process(argv, timeout=None, input=None, env=None, **kw):
        if argv[-1] != heat_module.__spec__.name:          # the mesh child and the others run as before
            return real(argv, timeout=timeout, input=input, env=env, **kw)
        reply = heat_module._reply(*json.loads(input))
        return types.SimpleNamespace(stdout=json.dumps(reply).encode(), returncode=0)
    monkeypatch.setattr(cad_replay, "run_process", run_process)


def iteration_refused(monkeypatch):
    """galerkin's iteration answers "not accepted" (None), as on a mesh it does not converge on."""
    from galerkin import _spd_solve
    monkeypatch.setattr(_spd_solve, "iterate_dirichlet", lambda *a, **k: None)


def without_pyamg(monkeypatch):
    """PyAMG hidden: the order 2 iteration's preconditioner is the diagonal (cad_structure_p2.preconditioner)."""
    import simcase
    monkeypatch.setattr(simcase, "amg_available", lambda: False)


@pytest.mark.parametrize("hidden", [False, True])
def test_ho4_a_refused_iteration_whose_factorization_does_not_fit_is_refused_by_name(plc, monkeypatch, hidden):
    from simcase.studio import cad_fill, cad_limits, cad_structure_p2
    plc.solid = single_box()
    in_process(monkeypatch)
    if hidden:
        without_pyamg(monkeypatch)
    used = cad_structure_p2.preconditioner()
    assert used == "diagonal" or not hidden
    iteration_refused(monkeypatch)
    # the check of section 15.4 itself is cad_fill's (tests/simcase/test_studio_cad_heat_p2_guard.py); here it answers
    # "does not fit", as the referee stopped at its share of the limit does
    monkeypatch.setattr(cad_fill, "heat_check_p2", lambda *a, **k: dict(fits=False, factor_mb=12345.2, method="referee_capped"))
    factored = []
    from simcase.studio import cad_structure_p2
    real = cad_structure_p2.heat_guard

    def watched(*a, **k):
        guard = real(*a, **k)

        def before(free):
            guard(free)
            factored.append(free)
        return before
    monkeypatch.setattr(cad_structure_p2, "heat_guard", watched)
    reply = run(slab_with_source(), h=0.6, element_order=2)
    assert reply["ok"] is False and reply["code"] == "CAD_HEAT", reply
    p = reply["params"]
    assert list(p)[:7] == ["reason", "unknowns", "factor_mb", "limit_mb", "preconditioner", "element_order", "factor_check"]
    assert p["reason"] == "unsolved" and p["element_order"] == 2 and p["limit_mb"] == cad_limits.limit_mb()
    assert p["preconditioner"] == used and p["unknowns"] > 10_000
    assert p["factor_mb"] == 12346 and p["factor_check"] == "referee_capped"
    assert reply["refused"] == (f"The heat system of {p['unknowns']:,} second-order unknowns was not solved: its iteration "
                                f"({used} preconditioner) was not accepted, and factoring it would need more than 12,346 MB, "
                                f"over the {cad_limits.limit_mb():,} MB memory limit. Use a larger mesh size or element order 1.")
    assert factored == []                        # nothing was factored


@pytest.mark.parametrize("hidden", [False, True])
def test_ho4_a_refused_iteration_whose_factorization_fits_is_factored_as_before(plc, monkeypatch, hidden):
    from simcase.studio import cad_structure_p2
    plc.solid = single_box()
    doc = slab_with_source()
    in_process(monkeypatch)
    if hidden:
        without_pyamg(monkeypatch)
    used = cad_structure_p2.preconditioner()
    assert used == "diagonal" or not hidden
    iterated = run(doc, h=0.6, element_order=2)["record"]
    assert iterated["solver"]["preconditioner"] == used and iterated["solver"]["factorized"] is False
    iteration_refused(monkeypatch)
    factored = run(doc, h=0.6, element_order=2)
    assert factored["ok"], factored
    record = factored["record"]
    assert record["solver"]["factorized"] is True
    # the same field as the iteration's, to the solver's tolerance, and the exact one of HO1
    points, T = every_node(record["field"])
    z = points[:, 2]
    exact = 300 + 1e6 * z * (0.005 - z) / (2 * 4.0)
    assert np.abs(T - exact).max() < TIGHT * (1e6 * 0.005 ** 2 / 32)


def test_section_28_5_a_count_of_740_270_is_not_refused_before_meshing_at_8192_mb(monkeypatch):
    """NIST FTC-06 rd in its air box with the air at 4.6 mm counts 740,270 tetrahedra (it meshed 885,915 and peaked at
    5,091 MB): at 1.86 times the count its estimate, 9,416 MB, was refused at 8,192 MB; at 1.2 times it is 6,142 MB."""
    import math
    from simcase.studio import cad_limits
    monkeypatch.setattr(cad_limits, "limit_mb", lambda: 8192)
    kinds = ["heat_run_order2"]
    assert cad_limits.before_meshing_refusal(740_270, kinds, 0, True) is None
    tetrahedra, nodes = cad_limits.before_meshing(740_270)
    assert math.ceil(cad_limits.expected_memory_mb(kinds, tetrahedra, nodes, 0, True)) == math.ceil(190 + 6.7 * 1.2 * 740.270)
    # the other kinds keep 1.86: the same count as an order 1 steady heat or a run not solved once is taken as before
    refused = cad_limits.before_meshing_refusal(740_270, kinds, 0, False)
    assert refused["params"] == dict(reason="memory", estimate=9416, limit=8192)
    # the line reaches 8,192 MB at about 995,000 counted tetrahedra, above the heat run's element limit
    assert cad_limits.before_meshing_refusal(995_000, kinds, 0, True) is None
    assert cad_limits.before_meshing_refusal(996_000, kinds, 0, True)["params"]["reason"] == "memory"


def test_section_28_5_a_mesh_larger_than_1_2_times_its_count_is_still_refused_after_meshing(monkeypatch):
    """The memory after meshing is taken at the mesh's own count: an air box can mesh 1.05 to 2.7 times its count, so under
    a smaller limit a run that passed before meshing can be refused once meshed."""
    from simcase.studio import cad_limits
    monkeypatch.setattr(cad_limits, "limit_mb", lambda: 5000)
    kinds = ["heat_run_order2"]
    assert cad_limits.before_meshing_refusal(500_000, kinds, 0, True) is None            # 190 + 6.7 x 600 = 4,210 MB
    after = cad_limits.after_meshing_refusal(kinds, 800_000, 150_000)                    # 1.6 times the count: 5,550 MB
    assert after["code"] == "CAD_RESULT_LIMIT" and after["params"]["reason"] == "memory"
    assert after["params"]["values"] == 190 + 6.7 * 800 and after["params"]["limit"] == 5000


def test_each_point_of_an_order_2_sweep_is_the_single_order_2_run_of_its_document(plc):
    """Section 28.1: a sweep of steady heat runs at element_order 2 solves every point as the steady heat run of the
    point's document at 2 (version 12 section 5: each point as a single run), so each point's summary, mesh key and
    mesh counts are those of that single run, bit for bit."""
    from simcase.studio import cad_sweep
    plc.solid = single_box()
    c = client()
    sweep = dict(id="st2", name="Sweep", kind="sweep",
                 parameter=dict(kind="material", material="m", key="thermal_conductivity"), values=[4, 8.5])
    doc = doc12([sweep])
    view = job(c, doc=doc, study="st2", h_mm=2, element_order=2)
    assert view["status"] == "done", view
    points = view["record"]["values"]["points"]
    assert [p["status"] for p in points] == ["done", "done"], points
    for k, point in enumerate(points):
        single = job(c, doc=cad_sweep.sweep_point(doc, sweep, k), h_mm=2, element_order=2)
        assert single["status"] == "done", single
        record = single["record"]
        assert record["mesh"]["element_order"] == 2
        assert point["summary"] == [[name, x] for name, x in cad_sweep.record_summary(record)]
        assert point["summary"][0] == ["element_order", 2]
        assert point["mesh_key"] == record["mesh_key"]
        assert point["mesh"] == dict(nodes=record["mesh"]["nodes"], tetrahedra=record["mesh"]["tetrahedra"])
