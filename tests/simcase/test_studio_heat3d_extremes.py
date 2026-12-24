# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""U3: ``GET /api/model3d/runs/{id}/extremes`` names the regions around Tmin and Tmax's node.

The answer is ``{"run", "temperature_min": {"node", "regions"}, "temperature_max": {...}}``: the distinct
region names of the tetrahedra that share the node, in the mesh's region order, from the mesh the
server holds (an HTTP view, F5). ``/values``, the run.json export and the stored record (format
thermal-steady3d-run-v1, F3) are unchanged. A run the server does not hold (unknown, or reopened
from a file before Recompute) is refused in the run routes' words (404, "no such 3D heat run").
"""
import json
import time

import numpy as np
import pytest

import simcase

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

from simcase.studio import app, model3d_api  # noqa: E402

CARD = __import__("pathlib").Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"


@pytest.fixture(scope="module")
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()


def solved(client, doc):
    run_id = client.post("/api/model3d/run", json={"doc": doc}).json()["run"]
    for _ in range(600):
        if client.get(f"/api/model3d/runs/{run_id}").json()["status"] != "running":
            break
        time.sleep(0.2)
    return run_id


def test_extremes_name_the_regions_around_the_nodes_of_a_held_run(client):
    doc = json.loads(CARD.read_text(encoding="utf-8"))
    doc["physics"]["heat"]["prescribed_temperature"] = {"z0": "300 K", "z1": "300 K"}   # Tmax on SiO2 / Si (top)
    run_id = solved(client, doc)
    values = client.get(f"/api/model3d/runs/{run_id}/values").json()
    extremes = client.get(f"/api/model3d/runs/{run_id}/extremes").json()
    mesh = model3d_api.runs.get(run_id).result.mesh
    assert extremes["run"] == run_id
    for key in ("temperature_min", "temperature_max"):
        node = values[key]["node"]
        ids = sorted({int(r) for r in mesh.regions[np.any(mesh.tets == node, axis=1)]})
        assert extremes[key] == {"node": node, "regions": [mesh.region_names[i] for i in ids]}
        assert values[key]["region"] in extremes[key]["regions"]
        assert "regions" not in values[key], "/values is unchanged"
    assert extremes["temperature_max"]["regions"] == ["SiO2", "Si (top)"]
    record = client.get(f"/api/model3d/runs/{run_id}/record").json()
    assert record["values"] == values, "the stored record (F3) is unchanged"


def test_a_run_the_server_does_not_hold_is_refused(client):
    for run_id in ("h3d-000000000000", "not-a-run"):
        reply = client.get(f"/api/model3d/runs/{run_id}/extremes")
        assert reply.status_code == 404 and reply.json()["detail"] == "no such 3D heat run"


def test_a_quadratic_thermoelastic_run_whose_hottest_node_is_an_edge_middle(client):
    """At element_order 2 the temperature has a value in the middle of each edge, numbered after the mesh's nodes: the
    values and the extremes read its place and regions there (the run failed with an IndexError)."""
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    doc = json.loads(CARD.read_text(encoding="utf-8"))
    doc["geometry"]["components"] = {"block": {
        "dimension": "3d", "length_unit": "mm", "background": {"material": "m"}, "features": [], "selections": {},
        "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1}}}
    doc["materials"] = {"m": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "thermal_conductivity": "10 W/(m K)",
                              "linear_expansion_coefficient": "12 ppm/K", "source": "test"}}
    # T = 300 K + 4 K x/mm + 5 K (x/mm) (2 - x/mm): highest at x = 1.4 mm, between the nodes at 1 and 2 mm
    doc["physics"] = {"p": {"type": "mechanics.thermoelastic3d", "element_order": 2, "stress_free_temperature": "300 K",
                            "supports": {"x1": "fixed"}, "prescribed_temperature": {"x0": "300 K", "x1": "308 K"},
                            "heat_source_density": "1e8 W/m^3"}}
    doc["mesh"] = {"element_size": "1.9 mm"}
    run_id = solved(client, doc)
    assert client.get(f"/api/model3d/runs/{run_id}").json()["status"] == "done"
    values = client.get(f"/api/model3d/runs/{run_id}/values").json()
    hottest = values["temperature_max"]
    assert hottest["node"] >= values["mesh"]["nodes"]
    assert abs(hottest["position_m"][0] - 1.5e-3) <= 1e-12 and abs(hottest["value"] - 309.75) <= 1e-6
    assert hottest["region"] == "background"
    extremes = client.get(f"/api/model3d/runs/{run_id}/extremes").json()
    assert extremes["temperature_max"] == {"node": hottest["node"], "regions": ["background"]}
