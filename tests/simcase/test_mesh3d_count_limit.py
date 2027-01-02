# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mesh.element_count_limit`` checked against the tetrahedra meshloom built (``E-MESH-COUNT``).

Before meshing, the limit is checked against the estimate (``E-MESH-ESTIMATE``); meshloom's
``max_points`` cap counts points, not tetrahedra. An estimate that under-counts therefore let a
mesh over the limit through: card 1 with the oxide and via controlled to 1.7 um was estimated at
516,431 tetrahedra and built with 734,088 under the 600,000 limit (2026-11-29). After meshing, on
the meshloom and builder routes, inside ``build_mesh3d``, a count above the limit is refused, so
nothing is returned or solved. A count equal to the limit is accepted.

Pre-registered (coordinator decision 2026-11-29), the words:
"component '<name>': the mesh has <actual> tetrahedra, over the limit of <limit>
(mesh.element_count_limit); the estimate was about <estimate>. Make the element sizes larger or raise
mesh.element_count_limit", code ``E-MESH-COUNT``, path ``mesh.element_count_limit``.

- A1' (main tier; defined only with OPENPHYSICS_GEOMETRY3D_FULL=1, run by geometry3d-full): the 3.4 um
  document with mesh.element_count_limit = 138,000, unpatched. ``build_mesh3d`` and ``simcase.run``
  refuse it with the words and the measured count (142,246 on Linux, 2026-11-29; another count is a
  determinism finding to report, not a failure); nothing is solved. The test asserts estimate <
  limit < built count, so it cannot pass if the estimate stops under-counting this document.
- A2 (PR): card 1 at 40 um with the estimate patched to 1: the limit equal to the count is
  accepted, one below it is refused.
- A3 (PR): the same on the builder route, card 2 at 0.1 m.
- A4' (PR, Studio): the 3.4 um document with the limit 138,000 (estimate 134,278, built 142,246),
  unpatched: the mesh job ends in error with the code and the words and keeps nothing, and Run
  ends in error with the same. It asserts estimate < limit < built count too.

A1 and A4 as first registered (A1: the 1.7 um document at the default limit, estimate 516,431; A4:
the 3.4 um document at 100,000, estimate 67,621) relied on an estimate that under-counted, which
the transition terms of the 3D estimate (#471) removed: the estimates are now 784,513 and 134,278.
On a base with them, A1 and A4 as registered fail, and the 1.7 um document is refused before
meshing with E-MESH-ESTIMATE (covered by test_mesh3d_estimate_transition.py's G-3). A1' and A4'
(coordinator's after-result re-registration, 2026-11-29) keep the property they protect: a mesh
whose estimate is under the limit and whose built count is over it is refused after meshing with
E-MESH-COUNT, by build, the Studio mesh job and the run, with nothing solved. The 3.4 um document is
the one the estimate still under-counts (142,246 / 134,278 = 1.059). No test now reaches the
after-meshing refusal at the default limit of 600,000; the code path is the same for any limit.
"""
import copy
import json
import os
import re
import time
from pathlib import Path

import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import simcase  # noqa: E402
from simcase import Document, DocumentError, GeometryError, build_mesh3d, run  # noqa: E402
from simcase import geometry_engine3d  # noqa: E402

FULL = os.environ.get("OPENPHYSICS_GEOMETRY3D_FULL") == "1"
STATIC = Path(simcase.__file__).parent / "studio" / "static"
CARD1 = STATIC / "model3d-layer-stack-3d.json"
CARD2 = STATIC / "model3d-via-slab-3d.json"
WORDS = re.compile(r"component '(?P<name>[^']+)': the mesh has (?P<actual>\d+) tetrahedra, over the limit of "
                   r"(?P<limit>\d+) \(mesh\.element_count_limit\); the estimate was about (?P<estimate>\d+)\. "
                   r"Make the element sizes larger or raise mesh\.element_count_limit")


def words(name, actual, limit, estimate):
    return (f"component '{name}': the mesh has {actual} tetrahedra, over the limit of {limit} "
            f"(mesh.element_count_limit); the estimate was about {estimate}. Make the element sizes larger or "
            "raise mesh.element_count_limit")


def card(path, **mesh):
    doc = json.loads(path.read_text(encoding="utf-8"))
    if path == CARD1:
        doc["mesh"].pop("controls", None)  # card 1 without its via mesh control: its geometry at this file's sizes
    doc["mesh"] = {**doc["mesh"], **mesh}
    return doc


def oxide_controlled(size_um, **mesh):
    """Card 1 as shipped plus element_size controls on the oxide region and the via box (X2')."""
    return card(CARD1, controls=[{"select": "SiO2", "element_size": f"{size_um} um"},
                                 {"select": "via", "element_size": f"{size_um} um"}], **mesh)


def refused(doc):
    with pytest.raises(GeometryError) as info:
        build_mesh3d(Document.from_dict(doc))
    exc = info.value
    assert exc.code == "E-MESH-COUNT" and exc.path == "mesh.element_count_limit", (exc.code, exc.path)
    return str(exc)


@pytest.fixture
def estimate_one(monkeypatch):
    """The meshloom route's estimate patched to 1, after its sizes are computed as before."""
    sizes = geometry_engine3d._sizes

    def patched(cx, comp, opts):
        h, _estimate = sizes(cx, comp, opts)
        return h, 1.0
    monkeypatch.setattr(geometry_engine3d, "_sizes", patched)


def test_a2_meshloom_route_count_equal_to_the_limit_is_taken_one_over_is_refused(estimate_one):
    count = len(build_mesh3d(Document.from_dict(card(CARD1))).mesh.tets)
    assert count == 6774
    assert len(build_mesh3d(Document.from_dict(card(CARD1, element_count_limit=count))).mesh.tets) == count
    assert refused(card(CARD1, element_count_limit=count - 1)) == words("stack3d", count, count - 1, 1)


def test_a3_builder_route_count_equal_to_the_limit_is_taken_one_over_is_refused(monkeypatch):
    doc = card(CARD2)
    count = len(build_mesh3d(Document.from_dict(doc)).mesh.tets)
    assert count == 23427
    # card 2: V = 4 m^3 at h = 0.1 m, sum(V / h^3) = 4000, so this factor makes the builder's estimate 1
    # (the builder imports it from geometry_engine3d when it prepares)
    monkeypatch.setattr(geometry_engine3d, "TETRAHEDRA_PER_VOLUME", 1 / 4000)
    assert len(build_mesh3d(Document.from_dict(card(CARD2, element_count_limit=count))).mesh.tets) == count
    assert refused(card(CARD2, element_count_limit=count - 1)) == words("c", count, count - 1, 1)


def test_run_refuses_before_solving(estimate_one, monkeypatch):
    import galerkin.thermal3d

    def no_solve(*args, **kwargs):
        raise AssertionError("solved a mesh over the limit")
    monkeypatch.setattr(galerkin.thermal3d, "solve_steady_heat_3d", no_solve)
    with pytest.raises(DocumentError) as info:          # run reports geometry refusals as DocumentError
        run(Document.from_dict(card(CARD1, element_count_limit=6773)), verbose=False)
    assert info.value.code == "E-MESH-COUNT" and str(info.value) == words("stack3d", 6774, 6773, 1)


#: the limit of A1' and A4': between the 3.4 um document's estimate (134,278) and its built count (142,246)
AFTER_MESHING_LIMIT = 138000

if FULL:
    def test_a1_the_oxide_controlled_card_at_3_4_um_over_its_limit_is_refused_after_meshing(monkeypatch):
        """A1': since #471's transition terms the 1.7 um document is refused before meshing
        (E-MESH-ESTIMATE, G-3); the 3.4 um document at 138,000 is still estimated under its limit."""
        import galerkin.thermal3d
        doc = oxide_controlled(3.4, element_count_limit=AFTER_MESHING_LIMIT)
        estimate = simcase.estimate_mesh3d(Document.from_dict(doc)).tetrahedra
        assert estimate == 134278 < AFTER_MESHING_LIMIT
        message = refused(doc)
        found = WORDS.fullmatch(message)
        assert found, message
        actual = int(found["actual"])
        print(f"A1': built {actual} tetrahedra (142246 on Linux, 2026-11-29); estimate {estimate}")
        assert estimate < AFTER_MESHING_LIMIT < actual
        assert message == words("stack3d", actual, AFTER_MESHING_LIMIT, estimate)

        def no_solve(*args, **kwargs):
            raise AssertionError("solved a mesh over the limit")
        monkeypatch.setattr(galerkin.thermal3d, "solve_steady_heat_3d", no_solve)
        with pytest.raises(DocumentError) as info:
            run(Document.from_dict(doc), verbose=False)
        assert info.value.code == "E-MESH-COUNT" and str(info.value) == message


# ----------------------------------------------------------------------------- A4, Studio

A4_LIMIT = 138000                   # A4': was 100,000 (see the module docstring)


@pytest.fixture
def client():
    pytest.importorskip("fastapi", reason="the studio extra is not installed")
    from fastapi.testclient import TestClient
    from simcase.studio import app, model3d_api
    yield TestClient(app), model3d_api
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def _until(get, done, limit=300.0):
    t0 = time.monotonic()
    while not done(status := get()):
        assert time.monotonic() - t0 < limit, status
        time.sleep(0.05)
    return status


def test_a4_studio_mesh_job_and_run_end_with_the_count_refusal(client):
    client, api = client
    doc = oxide_controlled(3.4, element_count_limit=A4_LIMIT)
    estimate = simcase.estimate_mesh3d(Document.from_dict(doc)).tetrahedra
    assert estimate == 134278 < A4_LIMIT

    started = client.post("/api/model3d/mesh", json={"doc": doc})
    assert started.status_code == 200, started.text
    job = started.json()["job"]
    status = _until(lambda: client.get(f"/api/model3d/jobs/{job}").json(), lambda s: s["status"] != "running")
    assert status["status"] == "error" and status["error"]["code"] == "E-MESH-COUNT", status
    found = WORDS.fullmatch(status["error"]["message"])
    assert found and int(found["actual"]) > A4_LIMIT, status
    actual = int(found["actual"])
    print(f"A4': built {actual} tetrahedra (142246 on Linux, 2026-11-29); estimate {estimate}")
    assert estimate < A4_LIMIT < actual
    assert status["error"]["message"] == words("stack3d", actual, A4_LIMIT, estimate)
    assert api.jobs.kept_for(doc, "stack3d") is None

    reply = client.post("/api/model3d/run", json={"doc": copy.deepcopy(doc)})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    final = _until(lambda: client.get(f"/api/model3d/runs/{run_id}").json(), lambda s: s["status"] != "running")
    assert final["status"] == "error" and final["error"] == {"message": status["error"]["message"],
                                                             "code": "E-MESH-COUNT"}, final
