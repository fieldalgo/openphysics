# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""RC3: the values-only form of a thermal-steady3d-run-v1 record (F3), server and browser.

Pre-registered check (fixed before implementation; never loosened; Studio 3D recovery, slice R1):
the server's ``record(maps="not kept")`` equals its kept record less ``surface``, with
``maps: "not kept"`` and ``counts: {surface_nodes, surface_triangles}`` taken from the map (the
surface temperature count, the indices over three), for card 1 at 40 um and card 2 at its default
mesh size; and the browser's values-only form of the server's kept record
(``valuesOnlyRecord`` of ``workspace-model3d-recovery.mjs``, which browser recovery writes for a run
whose map does not fit in 16 MiB) equals the server's form, keys in the same order. The browser
half on the committed fixture is in ``studio_model3d_recovery.cjs``.
"""
import base64
import json
import shutil
import subprocess
import time
from pathlib import Path

import pytest

import simcase

pytest.importorskip("fastapi", reason="the studio extra is not installed")
meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)
from fastapi.testclient import TestClient  # noqa: E402

from simcase.studio import app, model3d_api  # noqa: E402

STATIC = Path(simcase.__file__).resolve().parent / "studio" / "static"
CARDS = {"card 1 at 40 um": ("model3d-layer-stack-3d.json", "40 um"), "card 2": ("model3d-via-slab-3d.json", None)}
_BROWSER = r"""
import fs from 'node:fs';
const R = await import(process.argv[1]);
process.stdout.write(JSON.stringify(R.valuesOnlyRecord(JSON.parse(fs.readFileSync(0, 'utf8')))));
"""


@pytest.fixture(scope="module")
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()     # leave no kept mesh or run for a later test file in this process
    model3d_api.runs.runs.clear()


def solved(client, doc):
    reply = client.post("/api/model3d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    for _ in range(1500):
        status = client.get(f"/api/model3d/runs/{run_id}").json()
        if status["status"] != "running":
            break
        time.sleep(0.2)
    assert status["status"] == "done", status
    return run_id


def count(text: str, size: int) -> int:
    return len(base64.b64decode(text)) // size


@pytest.mark.parametrize("name", list(CARDS))
def test_values_only_record_is_the_kept_record_less_its_map(client, name):
    file, size = CARDS[name]
    doc = json.loads((STATIC / file).read_text(encoding="utf-8"))
    if size is not None:
        assert doc["mesh"]["element_size"] == size
    run_id = solved(client, doc)
    kept_reply = client.get(f"/api/model3d/runs/{run_id}/record")
    kept = kept_reply.json()
    bare = client.get(f"/api/model3d/runs/{run_id}/record", params={"maps": "not kept"}).json()
    assert kept["maps"] == "kept"
    surface = kept["surface"]
    expected = {k: v for k, v in kept.items() if k != "surface"}
    expected["maps"] = "not kept"
    expected["counts"] = {"surface_nodes": count(surface["temperature"], 4),
                          "surface_triangles": count(surface["indices"], 4) // 3}
    assert expected["counts"]["surface_triangles"] == surface["counts"]["triangles"]
    assert bare == expected and list(bare) == list(expected)
    # the browser's form of the server's kept record is the server's form
    node = shutil.which("node")
    if node is None:
        pytest.skip("node is not installed; studio_model3d_recovery.cjs checks the page module")
    done = subprocess.run([node, "--input-type=module", "-e", _BROWSER, (STATIC / "workspace-model3d-recovery.mjs").as_uri()],
                          input=kept_reply.text, capture_output=True, text=True, check=True)
    browser = json.loads(done.stdout)
    assert browser == bare and list(browser) == list(bare)
