# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Named tetrahedral boundaries from Studio's CAD document entry point."""
import base64
import os

import numpy as np
import pytest

pytest.importorskip("fastapi")
from fastapi.testclient import TestClient

from simcase.studio import app, cad_mesh, model3d_api

URL = "/api/model3d/cad/mesh"


@pytest.mark.parametrize("size", [None, False, -1, 0, "2 mm"])
def test_size_checked_before_meshing(size):
    result = TestClient(app).post(URL, json={"doc": {}, "h_mm": size}).json()
    assert not result["ok"] and result["code"] == "CAD_MESH_SIZE"


def test_invalid_mesh_envelope():
    assert TestClient(app).post(URL, json={"h_mm": 2}).status_code == 400


def test_native_concave_extrusion_and_geometry_cache(monkeypatch):
    if not os.environ.get("OPENPHYSICS_CAD_WORKER") or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")
    # The vertex mean is outside the L. The coordinates are metres in the document.
    corners = [(2, 3), (14, 3), (14, 5), (4, 5), (4, 15), (2, 15)]
    n = len(corners)
    sketch = dict(op="sketch", id="s", plane="XY",
                  points=[dict(id=f"p{i}", xy=[x/1000, y/1000]) for i,(x,y) in enumerate(corners)],
                  lines=[dict(id=f"edge{i}", start=f"p{i}", end=f"p{(i+1)%n}") for i in range(n)],
                  constraints=[dict(kind="fixed", id=f"fix{i}", point=f"p{i}") for i in range(n)])
    doc = dict(format="openphysics-cad", version=1, name="L profile", unit="m",
               commands=[sketch, dict(op="extrude", id="extr", sketch="s", body="part", depth=0.004)])
    client = TestClient(app)

    def request(size):
        return client.post(URL, json={"doc": doc, "h_mm": size}).json()

    with monkeypatch.context() as m:
        m.setattr(model3d_api.jobs, "claim_slot", lambda owner: False)
        assert request(1.5)["code"] == "CAD_MESH_BUSY"
    result = request(1.5)
    assert result["ok"], result
    assert not result["reused"]
    # adapter 3: meshes in the worker's millimetres and checks orientation exactly, slivers and the
    # mesher's failures, so no mesh of adapter 2 is reused under the new checks; adapter 4: meshloom
    # drops a facet point next to a vertex of its cavity (NEAR_POINT), which changes some meshes
    # under an unchanged meshloom version, so no mesh of adapter 3 is reused
    assert result["versions"]["adapter"] == 4
    stats = result["stats"]
    assert stats["min_signed_volume_mm3"] > 0
    assert stats["volume_mm3"] == pytest.approx(44*4)
    mesh = result["volume_mesh"]
    assert mesh["region_names"] == ["part"]
    prefix = "part/extr/s/"
    areas = {f["name"]: f["area_mm2"] for f in result["boundaries"]}
    assert areas == pytest.approx({prefix+"start":44, prefix+"end":44,
                                   **{prefix+f"side/edge{i}":4*length for i,length in enumerate([12,2,10,10,2,12])}})
    xyz = np.frombuffer(base64.b64decode(mesh["nodes_m"]), "<f8").reshape(-1, 3)
    for cap,z in [("start",0),("end",0.004)]:
        tri = np.frombuffer(base64.b64decode(mesh["boundary_faces"][prefix+cap]), "<u4").reshape(-1,3)
        assert np.allclose(xyz[tri,2], z)
    assert request(1.5)["reused"]
    monkeypatch.setattr(cad_mesh, "ADAPTER_VERSION", cad_mesh.ADAPTER_VERSION+1)
    changed = request(1.5)
    assert changed["ok"] and not changed["reused"] and changed["key"] != result["key"]
    assert request(0.0001)["code"] == "CAD_MESH_LIMIT"
