# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 3D run of a periodic cell (``homogenization3d_runs``, ``homogenization3d_heat_runs``) and the run as a material.

Criteria fixed on 2026-12-23 before the implementation (docs/packages/simcase/studio_3d.md), here:
- HS1: every result array of the route has the SHA-256 of ``simcase.run``'s, for a whole and a mirrored cell of both kinds;
- HS2: the tensors, regions and cell shown are the summary's;
- HS3: the material of the run is, letter for letter, what ``simcase material`` prints for the saved result;
- HS6: a refused cell in the command line's words;
- HS9: Cancel leaves no child within 2 s and keeps nothing.
The fields of the menu's cases are held to the engine's arrays on the drawn part of the cell.
"""
from __future__ import annotations

import base64
import copy
import json
import sys
import time
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient

import simcase
from simcase import Document, cli, run
from simcase.studio import app, heat3d_runs, homogenization3d_runs

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import test_effective_thermoelastic as et  # noqa: E402

CUBE = [{"name": "cube", "type": "box", "material": "stiff", **{f"{a}{e}": v for a in "xyz" for e, v in (("min", 0.25), ("max", 0.5))}}]


def cell(kind, mirrored) -> dict:
    entry = {"type": kind, "cell": "mirrored_octant" if mirrored else "whole"}
    return et.box((0.5,) * 3, CUBE, entry, 0.125, background="soft") if mirrored else et.box((1,) * 3, et.stack(1), entry, 0.5)


CASES = {f"{kind.split('.')[0]}-{shape}": cell(kind, shape == "mirrored") for kind in
         ("mechanics.homogenization3d", "thermal.homogenization3d") for shape in ("whole", "mirrored")}


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as cl:
        yield cl


def finish(client, doc, wanted="done"):
    reply = client.post("/api/model3d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run_id, end = reply.json()["run"], time.monotonic() + 120
    while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
        assert time.monotonic() < end
        time.sleep(0.05)
    assert status["status"] == wanted, status
    return run_id, status


@pytest.fixture(scope="module")
def ran(client):
    done = {}

    def get(name):
        if name not in done:
            done[name] = (finish(client, CASES[name])[0], run(Document.from_dict(copy.deepcopy(CASES[name])), verbose=False))
        return done[name]
    return get


def f32(text) -> np.ndarray:
    return np.frombuffer(base64.b64decode(text), dtype="<f4")


@pytest.mark.parametrize("name", CASES)
def test_hs1_hs2_the_route_is_simcase_run(client, ran, name):
    run_id, direct = ran(name)
    got = client.get(f"/api/model3d/runs/{run_id}/values").json()
    assert got["result_sha256"] == {k: et.sha(v) for k, v in direct.arrays().items()}
    summary = json.loads(simcase.results_common.dumps_summary(direct.summary()))
    for key in homogenization3d_runs.VALUES:
        assert got.get(key) == summary.get(key), key
    assert got["cell_mesh"] == summary["mesh"] and got["physics_type"] == summary["physics_type"]
    names = summary["component_order"] + (["1 K"] if name.startswith("mechanics") else [])
    assert [c["name"] for c in got["cases"]] == names
    record = client.get(f"/api/model3d/runs/{run_id}/record").json()
    assert record["result"] == name.split("-")[0] + "-homogenization3d-run-v1" and record["values"] == got
    # the fields of every case, on the drawn part: the engine's first nodes and tetrahedra
    s, n, t = direct.solution, got["mesh"]["nodes"], got["mesh"]["tetrahedra"]
    assert len(direct.mesh.tets) == t * (8 if name.endswith("mirrored") else 1)
    if name.startswith("mechanics"):
        node = np.linalg.norm(np.concatenate([s.displacement, direct.expansion.displacement[None]])[:, :n], axis=2)
        tet = homogenization3d_runs.von_mises(np.concatenate([s.stress, direct.expansion.stress[None]])[:, :t])
    else:
        node, tet = s.temperature[:, :n], np.linalg.norm(s.heat_flux[:, :t], axis=2)
    kept = heat3d_runs.runs.done(run_id).kept
    owner = homogenization3d_runs.triangle_tetrahedra(heat3d_runs.runs.done(run_id).result.mesh, kept)
    surface = record["surface"]
    assert np.array_equal(f32(surface["case_node_fields"]).reshape(len(names), -1),
                          node[:, kept.surface["surface_nodes"]].astype("<f4"))
    assert np.array_equal(f32(surface["case_triangle_fields"]).reshape(len(names), -1), tet[:, owner].astype("<f4"))
    # the probe and the surface answer one case
    point = [0.3, 0.3, 0.3]
    answer = client.post(f"/api/model3d/runs/{run_id}/probe", json={"point": point, "mode": 3}).json()
    assert (answer["case_index"], answer["case"]) == (3, names[2])
    shown = answer["von_mises_stress" if name.startswith("mechanics") else "heat_flux_magnitude"]["value"]
    assert shown == pytest.approx(tet[2, answer["tetrahedron"]], rel=1e-14)
    assert client.get(f"/api/model3d/runs/{run_id}/surface?mode={len(names) + 1}").json()["detail"] == f"case: 1 to {len(names)}"


@pytest.mark.parametrize("name", CASES)
def test_hs3_hs6_the_run_as_a_material(client, ran, name, tmp_path, capsys):
    run_id, direct = ran(name)
    direct.save(tmp_path / "saved")
    code = cli.main(["material", str(tmp_path / "saved")])
    printed = capsys.readouterr()
    reply = client.get(f"/api/model3d/runs/{run_id}/material")
    if name == "thermal-whole":                                       # a laminate conducts differently along its layers
        assert code == 2 and reply.status_code == 400 and f"error: {reply.json()['detail']}\n" == printed.err
        return
    assert code == 0 and reply.json()["text"] + "\n" == printed.out
    assert (f"note: {reply.json()['omitted']}\n" if reply.json()["omitted"] else "") == printed.err
    assert bool(reply.json()["omitted"]) == (name == "mechanics-whole")


def test_only_a_cell_gives_a_material(client):
    doc = et.heated((1, 1, 1), et.stack(1), 0.5, ("z0",))
    run_id, _status = finish(client, {**doc, "physics": {"p": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"}}}})
    reply = client.get(f"/api/model3d/runs/{run_id}/material")
    assert reply.status_code == 400 and "is not a periodic cell" in reply.json()["detail"]


def test_a_cell_that_does_not_match_and_one_too_large(client, monkeypatch):
    whole = copy.deepcopy(CASES["mechanics-mirrored"])
    whole["physics"]["p"]["cell"] = "whole"
    words = {}
    for name, doc in {"unmatched": whole, "large": CASES["mechanics-mirrored"]}.items():
        document = Document.from_dict(copy.deepcopy(doc))
        mesh = simcase.build_thermal3d_mesh(document)
        if name == "large":
            monkeypatch.setattr(homogenization3d_runs, "MAXIMUM_UNKNOWNS", 1000)
        try:
            homogenization3d_runs.check(document, mesh)
        except simcase.DocumentError as exc:
            words[name] = (exc.path, str(exc))
    assert words["large"][0] == "mesh.element_size" and "Studio solves at most 1,000" in words["large"][1]
    monkeypatch.undo()
    _run, status = finish(client, whole, "error")
    assert status["error"]["path"] == words["unmatched"][0] == "physics.p.cell"
    assert status["error"]["message"] in words["unmatched"][1]


def test_hs9_cancel_ends_the_child(client):
    slow = cell("mechanics.homogenization3d", True)
    slow["mesh"]["element_size"] = "0.0625 mm"
    run_id = client.post("/api/model3d/run", json={"doc": slow}).json()["run"]
    end = time.monotonic() + 90
    while client.get(f"/api/model3d/runs/{run_id}").json()["step"] != "solve":
        assert time.monotonic() < end
        time.sleep(0.02)
    held = heat3d_runs.runs.get(run_id)
    while held.solve_process is None and time.monotonic() < end:
        time.sleep(0.02)
    time.sleep(0.5)                                                   # solving
    assert held.solve_process.is_alive()
    start = time.monotonic()
    reply = client.post(f"/api/model3d/runs/{run_id}/cancel").json()
    assert reply["cancelled"] and reply["solve"]["exited"] and not held.solve_process.is_alive()
    assert time.monotonic() - start <= 2 and not Path(held.solve_dir).exists()
    assert client.get(f"/api/model3d/runs/{run_id}/material").status_code == 409
