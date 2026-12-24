# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio runs a document whose element size is written ``{"value", "accept"}`` as the plain one.

Until 2026-12-24 the regions documents failed after the solve with "summary mesh disagrees with the result": the page looked for
the size at ``mesh.element_size``, and the summary names it at ``mesh.element_size.value``.
"""
import copy
import json
from pathlib import Path

import pytest

pytest.importorskip("fastapi")
from fastapi.testclient import TestClient

from simcase.studio import flow3d_runs, server, thermal_api as thermal, thermal_regions_api as regions

EXAMPLES = Path(__file__).resolve().parents[2]/"examples"/"simcase"
KINDS = {"thermal_regions": "/api/thermal/run", "layered_wall": "/api/thermal/run",
         "transient_thermal_regions": "/api/thermal/transient/run", "joule_temperature_regions": "/api/joule/run"}


@pytest.fixture
def client(monkeypatch):
    monkeypatch.setattr(server, "_thermal_jobs", thermal.ThermalJobs())
    monkeypatch.setattr(server, "_region_limits", regions.RegionLimits())
    monkeypatch.setattr(server, "_start_thermal_thread", lambda target, args: target(*args))
    with TestClient(server.app) as value:
        yield value


def result(client, route, doc):
    reply = client.post(route, json={"doc": doc, "client_revision": 3, "request_seq": 5})
    assert reply.status_code == 200, reply.text
    job = reply.json()["job"]
    status = client.get(f"/api/jobs/{job}").json()
    assert status["status"] == "done", status
    return client.get(f"/api/jobs/{job}/result").json()


@pytest.mark.parametrize("name", KINDS)
def test_a_run_with_an_accepted_element_size(client, name):
    plain = json.loads((EXAMPLES/f"{name}.json").read_text(encoding="utf-8"))
    data = copy.deepcopy(plain)
    data["mesh"]["element_size"] = {"value": plain["mesh"]["element_size"], "accept": {"W-MAGNITUDE": "checked"}}
    want, got = result(client, KINDS[name], plain), result(client, KINDS[name], data)
    assert got["summary"]["mesh"] == want["summary"]["mesh"]
    # the names of the job, and the summary, which names the size at its own place
    own = {"summary", "job", "result_id", *(k for k in want if k.endswith("_url"))}
    differ = [k for k in want if k not in own and got[k] != want[k]]
    assert want.keys() == got.keys() and len(want.keys() - own) > 3 and differ == []


def test_the_flow_page_offers_a_size_for_an_accepted_one():
    seen = []

    def count(size):
        seen.append(size)
        return 10
    doc = {"mesh": {"element_size": {"value": "0.15 mm", "accept": {"W-MAGNITUDE": "checked"}}}}
    assert flow3d_runs.fitting_size(doc, 16824, count=count) == flow3d_runs.fitting_size(
        {"mesh": {"element_size": "0.15 mm"}}, 16824, count=count) is not None
    assert seen[0] == seen[1] and seen[0].endswith(" mm")
