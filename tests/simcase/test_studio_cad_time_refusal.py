# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""CAD_MESH_LIMIT ``time`` through the server (cad_document_v9.md section 7 and v12.md section 8): the worker
counts F, the analytic curved faces of hole and pattern tools, during the replay for meshing and refuses
above 400 before the boolean; the server answers that refusal unchanged, before meshing, from the mesh,
estimate, study and job routes, and it comes before the element check. Needs the pinned CAD worker (with
the time estimate) and the compiled mesher."""
import copy

import pytest
import cad_worker


from simcase.studio import cad_mesh, cad_study

L, W = 262, 12
TIME = {"reason": "time", "estimate": 401, "limit": 400}


@pytest.fixture(autouse=True)
def native():
    if not cad_worker.worker_path():
        pytest.skip("Pinned CAD worker required")
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Compiled mesher required")


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass

    def child_running(self):
        return False


def k(id, kind, **f):
    return dict(id=id, kind=kind, **f)


def rect(id, plane, x, y, w, h, p):
    n = [p + s for s in "abcd"]
    xy = [[x, y], [x + w, y], [x + w, y + h], [x, y + h]]
    lines = [[p + "1", n[0], n[1]], [p + "2", n[1], n[2]], [p + "3", n[2], n[3]], [p + "4", n[3], n[0]]]
    return dict(op="sketch", id=id, plane=plane, points=[dict(id=i, xy=[v + 0.1 for v in c]) for i, c in zip(n, xy)],
                lines=[dict(id=i, start=s, end=e) for i, s, e in lines], arcs=[], circles=[],
                constraints=[k(p + "x", "coordinate", point=n[0], axis="x", value=x),
                             k(p + "y", "coordinate", point=n[0], axis="y", value=y),
                             k(p + "h1", "horizontal", line=lines[0][0]), k(p + "v1", "vertical", line=lines[1][0]),
                             k(p + "h2", "horizontal", line=lines[2][0]), k(p + "v2", "vertical", line=lines[3][0]),
                             k(p + "w", "length", line=lines[0][0], value=w), k(p + "h", "length", line=lines[1][0], value=h)])


def points(id, coords):
    return dict(op="sketch", id=id, plane="wp9", points=[dict(id=f"{id}p{i}", xy=[x, y]) for i, (x, y) in enumerate(coords)],
                lines=[], arcs=[], circles=[],
                constraints=[c for i, (x, y) in enumerate(coords)
                             for c in (k(f"{id}x{i}", "coordinate", point=f"{id}p{i}", axis="x", value=x),
                                       k(f"{id}y{i}", "coordinate", point=f"{id}p{i}", axis="y", value=y))])


def model(extra, holes=True):
    """A 262 x 12 x 2 mm plate, a hole of 16 points patterned 25 times: F = 16 + 24 x 16 = 400; ``extra``
    adds a hole of one point, F = 401 (the worker's test, as a version 12 document with a study);
    without ``holes``, the plate alone (F = 0)."""
    grid = [[2 + 2 * (i % 4), 3 + 2 * (i // 4)] for i in range(16)]
    commands = [rect("sketch1", "XY", 0, 0, L, W, "a"),
                dict(op="extrude", id="extrude2", sketch="sketch1", body="body3", operation="new", depth=2, flip=False)]
    if holes:
        commands += [points("sketch4", grid),
                     dict(op="hole", id="hole5", sketch="sketch4", body="body3", diameter=0.5, depth="through"),
                     dict(op="pattern", id="pattern6", body="body3", features=["hole5"], kind="linear",
                          direction=dict(plane="XY", axis="x", flip=False), spacing=10, count=25)]
    if extra:
        commands += [points("sketch7", [[255, 3]]),
                     dict(op="hole", id="hole8", sketch="sketch7", body="body3", diameter=0.5, depth="through")]
    face = "body3/extrude2/sketch1/start"
    return dict(format="openphysics-cad", version=12, name="Part", unit="mm", next_id=100, files=[],
                workplanes=[dict(id="wp9", on_face="body3/extrude2/sketch1/end", offset=0)], commands=commands,
                materials=[dict(id="mat90", name="Steel", thermal_conductivity=50.0, density=7800.0, specific_heat=460.0)],
                bodies=[dict(body="body3", material="mat90")], interfaces=[],
                conditions=[dict(id="bc91", kind="fixed_temperature", kelvin=400.0, faces=[face], unresolved=[])],
                studies=[dict(id="study92", name="T", kind="transient_heat", initial_kelvin=300.0,
                              time=dict(end_s=1.0, steps=2))])


def is_time(reply):
    return (reply.get("ok"), reply.get("code"), reply.get("params")) == (False, "CAD_MESH_LIMIT", TIME)


def test_f_401_is_refused_for_time_by_every_route():
    doc = model(True)
    cad_mesh._cache.clear()
    assert is_time(cad_mesh.generate(copy.deepcopy(doc), 10, None, jobs=Jobs()))
    assert is_time(cad_study.estimate(copy.deepcopy(doc), "study92", 10))
    assert is_time(cad_study.estimate(copy.deepcopy(doc), None, 10))
    assert is_time(cad_study.run(copy.deepcopy(doc), "study92", 10, jobs=Jobs()))
    from simcase.studio import cad_runs
    assert is_time(cad_runs.CadRuns(Jobs()).start(copy.deepcopy(doc), "study92", 10))  # refused before the job
    from fastapi.testclient import TestClient
    from simcase.studio import app
    assert is_time(TestClient(app).post("/api/model3d/cad/estimate", json=dict(doc=doc, study="study92", h_mm=10)).json())


def test_time_comes_before_the_element_check():
    """At h 0.27 mm the plate without holes is over the 1 350 000 expected tetrahedra a transient heat run is
    counted against before meshing (version 16 section 24; its count is about 1.76 million): with F = 401 the
    worker refuses for time during its replay, before there is a PLC to estimate; the plate without holes
    (F = 0) reaches the element check."""
    over = cad_study.estimate(model(True), "study92", 0.27)
    assert is_time(over), over
    plain = cad_study.estimate(model(False, holes=False), "study92", 0.27)
    assert (plain["code"], plain["params"]["reason"]) == ("CAD_MESH_LIMIT", "elements"), plain
    assert plain["params"]["estimate"] > plain["params"]["estimate_limit"] == 1350000
    assert plain["params"]["limit"] == 900000


def test_f_400_passes_the_replay_for_meshing():
    """F = 400 is not refused for time: the estimate (a replay for meshing) answers, and a job starts."""
    from simcase.studio import cad_runs
    out = cad_study.estimate(model(False), "study92", 10)
    assert out["ok"] and out["tetrahedra"] > 0, out
    runs = cad_runs.CadRuns(Jobs())
    started = runs.start(model(False), "study92", 10)
    assert started["ok"], started
    run = runs.runs[started["run"]]
    runs.cancel(started["run"])
    # a cancelled run's thread goes on to its next step (cad_runs._RunSlot): wait for it to end, so that its
    # checks before meshing do not run in the tests after this one
    assert run.ended.wait(120)
