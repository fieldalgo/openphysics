# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Version 16 section 4.9 on the order 2 structural records: a structural and a heat-structure study at element order
2, straight and curved, end their record with ``accepted_bodies`` when a body was accepted, on the job route (cad_runs)
and on the synchronous route (cad_study.run) alike, and have no such key otherwise.

No solid the pinned worker reads is accepted (box_mm.step passes every kernel test, test_studio_cad_accepted_record.py),
so the replay's list is given here (cad_assembly.accepted_bodies); everything after it is the server's own. Needs the
pinned CAD worker and the compiled mesher; without them the tests are skipped, not passed.
"""
import time

import pytest

import test_studio_cad_curved as C
import test_studio_cad_order2_limits as O
from simcase.studio import cad_assembly, cad_runs, cad_study

GAP = {"class": "SmBrep", "number": 0, "label": "Bad Gap: Edge/Vertex gap across Edgeuse start larger than tol", "count": 2}


@pytest.fixture
def native():
    import cad_worker
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def straight(kind):
    doc = O.bimetal_cantilever(2.0)
    if kind == "thermo_structural":
        held = doc["conditions"][0]["faces"]
        doc = dict(doc, conditions=doc["conditions"] + [dict(id="bc3", kind="fixed_temperature", kelvin=350.0,
                                                             faces=held, unresolved=[])],
                   studies=[dict(id=s["id"], name=s["name"], kind="thermo_structural", reference_kelvin=300.0,
                                 element_order=2) for s in doc["studies"]])
    return doc, 2.0, "body3"


def curved(kind):
    doc = C.quarter()
    find = C.faces(doc)
    conditions = C.symmetry(find) + [dict(kind="pressure", pa=1e7, faces=find("body3", "cylinder", radius=C.A))]
    if kind == "thermo_structural":
        conditions += [dict(kind="fixed_temperature", kelvin=350.0, faces=find("body3", "cylinder", radius=C.A))]
    import math
    return C.study(doc, conditions, kind, "curved"), math.sqrt(2 * C.B * C.B + C.L * C.L) / 20, "body3"


def on_the_job_route(doc, h):
    class Slots(O.Jobs):
        def child_running(self):
            return False
    runs = cad_runs.CadRuns(Slots())
    started = runs.start(doc, "study99", h)
    assert started["ok"], started
    end = time.monotonic() + 600
    while time.monotonic() < end:
        status = runs.status(started["run"])
        if status["status"] != "running":
            return status
        time.sleep(0.1)
    raise AssertionError("the run did not end")


@pytest.mark.parametrize("kind", ["structural", "thermo_structural"])
@pytest.mark.parametrize("shape", ["straight", "curved"])
def test_an_order_2_structure_record_ends_with_accepted_bodies(native, monkeypatch, kind, shape):
    if shape == "curved":
        real = C.cad_replay.replay

        def replay(doc, *args, **kwargs):          # the worker's reader does not take element_shape (as test_studio_cad_curved)
            if isinstance(doc, dict) and doc.get("studies"):
                doc = dict(doc, studies=[{k: v for k, v in s.items() if k != "element_shape"} for s in doc["studies"]])
            return real(doc, *args, **kwargs)
        monkeypatch.setattr(C.cad_replay, "replay", replay)
        doc, h, body = curved(kind)
    else:
        doc, h, body = straight(kind)
    status = on_the_job_route(doc, h)
    assert status["status"] == "done", status
    assert "accepted_bodies" not in status["record"]                      # nothing accepted: no key
    listed = [{"body": body, "tests": [GAP]}]
    monkeypatch.setattr(cad_assembly, "accepted_bodies", lambda solid: listed)
    for record in (on_the_job_route(doc, h)["record"],
                   cad_study.run(doc, "study99", h, None, jobs=O.Jobs())["record"]):
        assert record["mesh"]["element_order"] == 2
        assert list(record)[-1] == "accepted_bodies" and record["accepted_bodies"] == listed
