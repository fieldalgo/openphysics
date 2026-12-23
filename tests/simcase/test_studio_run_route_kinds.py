# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""POST /api/run starts a job only for a kind whose result it shows; any other kind is refused first.

The optical run route's job reads the optical runner's result (``runner.RunResult``: the mesh and the
modes). A thermal.steady3d document was accepted (200 {"job"}), solved in full, and its job then
ended "Studio failed unexpectedly". The server log said 'Thermal3DRunResult' object has no attribute
'triangles'. The route now asks ``simcase.result_types``: a kind whose result types hold no ``RunResult`` is
refused with 400 before a job exists, coded E-CONTRACT at the entry's ``physics.<name>.type``. Kinds refused
by name before keep their words. A kind the Studio 3D run takes (``run_kinds.RUN_KINDS``) is sent to the 3D
model page; any other kind is sent to Python and the CLI. The 2D optical run is unchanged.
"""
import copy
import dataclasses
import json
import time
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
#: the installed package's Studio documents (the installed suite copies tests, not package sources)
CARD = Path(__import__("simcase").__file__).resolve().parent / "studio" / "static" / "model3d-layer-stack-3d.json"
TODAY = {  # the words the kinds refused before this change answer, unchanged
    "thermoelastic_bar": "mechanics.thermoelastic2d is headless Python/CLI only; Studio does not support its input or results",
    "cavity_box": "em.cavity3d is available through Python and the CLI; Studio supports 2D only",
}
STEADY3D = ("thermal.steady3d runs as a 3D model in Studio (Model library, 3D models) or through Python and "
            "the CLI; a run here shows Optical waveguide results only")


@pytest.fixture(scope="module")
def server():
    pytest.importorskip("fastapi")
    from simcase.studio import server
    return server


@pytest.fixture
def client(server):
    from fastapi.testclient import TestClient
    return TestClient(server.app)


@pytest.fixture
def solves(server, monkeypatch):
    """Every solver entry the route can reach, counted: each kind's run and the job thread."""
    from simcase import registry
    calls = []
    for kind in registry.kinds():
        monkeypatch.setitem(registry._KINDS, kind.name, dataclasses.replace(
            kind, run=lambda *a, _k=kind, _run=kind.run, **kw: calls.append(_k.name) or _run(*a, **kw)))
    real_job = server._run_job
    monkeypatch.setattr(server, "_run_job", lambda job, doc: calls.append("job") or real_job(job, doc))
    return calls


def document_of(kind):
    """A document of the kind: an example, the 3D model card for the 3D heat kind, or, for a kind that
    ships neither (a kind added later), a shipped document of its geometry with its first type, which
    the route must refuse before a solve whether or not the reader takes it."""
    from simcase import examples, registry
    if kind.name == "thermal.steady3d":
        return json.loads(CARD.read_text(encoding="utf-8"))
    name = next((n for n, d in sorted(examples.EXAMPLES.items()) if registry.kind_of(d).name == kind.name), None)
    if name is not None:
        return copy.deepcopy(examples.EXAMPLES[name])
    doc = json.loads(CARD.read_text(encoding="utf-8")) if kind.geometry_3d else copy.deepcopy(examples.EXAMPLES["thermal_slab"])
    for p in doc["physics"].values():
        p["type"] = sorted(kind.types)[0]
    return doc


def wait(client, job):
    t0 = time.time()
    while (status := client.get(f"/api/jobs/{job}").json())["status"] == "running":
        assert time.time() - t0 < 180
        time.sleep(0.2)
    return status


def test_every_registered_kind_is_run_to_a_shown_result_or_refused_before_a_solve(client, solves):
    from simcase import registry
    from simcase.runner import RunResult
    seen = []
    for kind in registry.kinds():
        doc = document_of(kind)
        if kind.name == "em.modes2d":
            doc["study"] = {"type": "single"}
        reply = client.post("/api/run", json={"doc": doc})
        if RunResult in kind.result_types:
            assert reply.status_code == 200, (kind.name, reply.text)
            assert wait(client, reply.json()["job"])["status"] == "done", kind.name
            assert client.get(f"/api/jobs/{reply.json()['job']}/result").status_code == 200
        else:
            assert reply.status_code == 400, (kind.name, reply.status_code, reply.text[:200])
            assert reply.json()["detail"] != "Studio failed unexpectedly; the details are in the server log"
            assert [c for c in solves if c != "em.modes2d" and c != "job"] == [], kind.name
        seen.append(kind.name)
    assert "thermal.steady3d" in seen and "em.modes2d" in seen
    assert solves.count("job") == 1     # the em.modes2d run only


def test_the_3d_heat_kind_is_sent_to_the_3d_model_page(client, solves):
    reply = client.post("/api/run", json={"doc": json.loads(CARD.read_text(encoding="utf-8"))})
    assert reply.status_code == 400 and reply.json() == {"detail": STEADY3D, "code": "E-CONTRACT", "path": "physics.heat.type"}
    assert reply.headers["cache-control"] == "no-store"
    assert solves == []


def test_a_kind_no_list_names_is_refused_before_a_solve(client, solves, server, monkeypatch):
    # the 3D heat kind with a result type of its own, and no page that runs it: as a new kind would be
    from simcase import registry
    from simcase.studio import run_kinds

    class OwnResult:
        pass
    kind = registry._KINDS["thermal.steady3d"]
    monkeypatch.setitem(registry._KINDS, kind.name, dataclasses.replace(kind, result_types=(OwnResult,)))
    monkeypatch.setattr(run_kinds, "RUN_KINDS", {})
    reply = client.post("/api/run", json={"doc": json.loads(CARD.read_text(encoding="utf-8"))})
    assert reply.status_code == 400
    assert reply.json() == {"detail": "thermal.steady3d runs through Python and the CLI; Studio does not show its results",
                            "code": "E-CONTRACT", "path": "physics.heat.type"}
    assert solves == []


@pytest.mark.parametrize("name", ["flow_channel_post", "topology_cantilever2d", "homogenization_fiber_composite",
                                  "homogenization_via_sheet"])
def test_a_kind_of_the_2d_physics_page_is_sent_there(client, solves, name):
    path = Path(__file__).resolve().parents[2] / "examples" / "simcase" / f"{name}.json"
    doc = json.loads(path.read_text(encoding="utf-8"))
    (entry, physics), = doc["physics"].items()
    reply = client.post("/api/run", json={"doc": doc})
    assert reply.status_code == 400
    assert reply.json() == {
        "detail": f"{physics['type']} runs on Studio's 2D physics page (Model library, 2D physics) or through Python "
                  "and the CLI; a run here shows Optical waveguide results only",
        "code": "E-CONTRACT", "path": f"physics.{entry}.type"}
    assert solves == []


@pytest.mark.parametrize("name", sorted(TODAY))
def test_the_kinds_refused_before_keep_their_words(client, solves, name):
    from simcase import examples
    reply = client.post("/api/run", json={"doc": copy.deepcopy(examples.EXAMPLES[name])})
    assert reply.status_code == 400 and reply.json() == {"detail": TODAY[name]}
    assert solves == []
