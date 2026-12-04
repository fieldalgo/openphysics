# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Mesh and Run of a 3D model with ``extrude`` features in Studio (slice E1 of the Studio 3D builder).

Pre-registered (fixed before measuring; never loosened), on X2 (one trapezoid extrude) and X4 (two
slab layers and a trapezoid extrude across their interface):

- mesh to display: every exterior or interface triangle of the mesh has a display face id, and that
  face's name set equals the set of part surfaces that hold the triangle, found here from the
  document's numbers alone (the planes of the domain, the layers and the extrude's caps and sides):
  0 triangles without a face, 0 mismatches. Through the mesh job, every face is meshed and its
  triangles lie on its plane (a sloped side: on the plane of its normal).
- run: X4 through ``POST /api/model3d/run`` with 300 K on z0 and 301 K on z1 answers; with no source
  the heat rates of z0 and z1 balance (relative residual <= 1e-10). The 3D route has no balance
  tolerance of its own; 1e-10 is the one the thermal checks use (``relative_conservation_residual``
  in tests/simcase/test_thermal*.py). With one conductivity everywhere the exact answer is linear
  in z, which P1 holds: max nodal
  \\|T_h - T\\| <= 1e-10 K and the top heat rate within 1e-9 relative (W7's thresholds).
"""
import base64
import copy
import time

import numpy as np
import pytest

from model3d_fixtures import doc as geometry_doc

pytest.importorskip("fastapi", reason="the studio extra is not installed")
meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from fastapi.testclient import TestClient  # noqa: E402

from simcase import build_mesh3d  # noqa: E402
from simcase.studio import app, mesh3d_jobs, model3d_api  # noqa: E402

WAIT = 300.0
MM = 1e-3
TRAP = [(3.0, 2.0), (7.0, 2.0), (6.0, 5.0), (4.0, 5.0)]         # The trapezoid's corners (mm), counter-clockwise
TRAP_PARTS = ["y0", "right", "y1", "left"]                      # contract A4, edge by edge


@pytest.fixture
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def b64(view, key, dtype, width=1):
    a = np.frombuffer(base64.b64decode(view[key]), dtype=np.dtype(dtype).newbyteorder("<"))
    return a.reshape(-1, width) if width > 1 else a


# ---- the surfaces of X2 and X4, from their numbers --------------------------------------------------

def _in_trapezoid(p, tol):
    return all((b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]) >= -tol
               for a, b in zip(TRAP, TRAP[1:] + TRAP[:1]))


def surfaces(pad_z, layers):
    """name -> test(points in mm) of every part surface: the domain's faces, each layer's caps and
    sides, the extrude's caps (inside the trapezoid) and sides (on an edge's line, within its z)."""
    tol = 1e-9
    out = {}
    for a, axis in enumerate("xyz"):
        for side, at in (("0", 0.0), ("1", (10.0, 10.0, 2.5)[a])):
            out[f"domain.{axis}{side}"] = lambda pts, a=a, at=at: bool(np.all(np.abs(pts[:, a] - at) <= tol))
    for name, z0, z1 in layers:
        out[f"stack.{name}.bottom"] = lambda pts, z=z0: bool(np.all(np.abs(pts[:, 2] - z) <= tol))
        out[f"stack.{name}.top"] = lambda pts, z=z1: bool(np.all(np.abs(pts[:, 2] - z) <= tol))
        for a, axis in enumerate("xy"):
            for side, at in (("0", 0.0), ("1", 10.0)):
                out[f"stack.{name}.domain.{axis}{side}"] = lambda pts, a=a, at=at, z0=z0, z1=z1: bool(
                    np.all(np.abs(pts[:, a] - at) <= tol) and np.all((pts[:, 2] >= z0 - tol) & (pts[:, 2] <= z1 + tol)))
    for cap, z in (("bottom", pad_z[0]), ("top", pad_z[1])):
        out[f"pad.{cap}"] = lambda pts, z=z: bool(np.all(np.abs(pts[:, 2] - z) <= tol)
                                                  and all(_in_trapezoid(p, tol) for p in pts))
    for part, (a, b) in zip(TRAP_PARTS, zip(TRAP, TRAP[1:] + TRAP[:1])):
        def side(pts, a=a, b=b):
            length = np.hypot(b[0] - a[0], b[1] - a[1])
            off = ((b[0] - a[0]) * (pts[:, 1] - a[1]) - (b[1] - a[1]) * (pts[:, 0] - a[0])) / length
            along = ((pts[:, 0] - a[0]) * (b[0] - a[0]) + (pts[:, 1] - a[1]) * (b[1] - a[1])) / length
            return bool(np.all(np.abs(off) <= tol) and np.all((along >= -tol) & (along <= length + tol))
                        and np.all((pts[:, 2] >= pad_z[0] - tol) & (pts[:, 2] <= pad_z[1] + tol)))
        out[f"pad.{part}"] = side
    return out


def trapezoid(zmin, zmax, material):
    return {"name": "pad", "type": "extrude", "zmin": zmin, "zmax": zmax, "material": material,
            "profile": {"type": "trapezoid", "cx": 5, "y": 2, "w": 4, "w_top": 2, "h": 3}}


def x2():
    return geometry_doc([trapezoid(0, 1, "m")])


def x4():
    slabs = {"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "a", "thickness": 1, "material": "ma"}, {"name": "b", "thickness": 1.5, "material": "mb"}]}
    return geometry_doc([slabs, trapezoid(0.5, 2, "mc")])


CASES = {"X2 trapezoid": (x2, (0.0, 1.0), []),
         "X4 beside layers": (x4, (0.5, 2.0), [("a", 0.0, 1.0), ("b", 1.0, 2.5)])}


@pytest.mark.parametrize("case", list(CASES))
def test_every_mesh_triangle_maps_to_the_display_face_of_its_names(case):
    make, pad_z, layers = CASES[case]
    doc = make()
    built = build_mesh3d(doc)
    display = model3d_api.display_view(doc)
    names = {f["id"]: set(f["names"]) for f in display["faces"]}
    used, local, faces, _, _ = mesh3d_jobs._surface(built)
    nodes = np.asarray(built.mesh.nodes)[used] / MM
    table = surfaces(pad_z, layers)
    missing = mismatches = 0
    for tri, face in zip(local.tolist(), faces.tolist()):
        if face not in names:
            missing += 1
            continue
        held = {name for name, holds in table.items() if holds(nodes[tri])}
        mismatches += held != names[face]
    assert set(faces.tolist()) == set(names), "every display face is meshed"
    sloped = sum(1 for f in display["faces"] if f["axis"] is None)
    print(f"mesh to display {case}: {len(faces)} triangles on {len(names)} faces ({sloped} sloped), "
          f"{missing} without a face, {mismatches} mismatches")
    assert sloped == (2 if case == "X2 trapezoid" else 4)
    assert (missing, mismatches) == (0, 0)


def wait(client, url, limit=WAIT):
    t0 = time.monotonic()
    while True:
        status = client.get(url).json()
        if status["status"] != "running":
            return status
        assert time.monotonic() - t0 < limit, status
        time.sleep(0.05)


def test_the_mesh_job_answers_every_face_of_an_extrude_on_its_plane(client):
    doc = x4()
    check = client.post("/api/model3d/check", json={"doc": doc, "component": "c"}).json()
    assert check["ok"] and check["mesh"]["ok"] and check["mesh"]["estimate"]["route"] == "meshloom"
    job = client.post("/api/model3d/mesh", json={"doc": doc, "component": "c"}).json()["job"]
    status = wait(client, f"/api/model3d/jobs/{job}")
    assert status["status"] == "done", status
    view = client.get(f"/api/model3d/jobs/{job}/result").json()
    display = model3d_api.display_view(doc)
    key = lambda f: (f["id"], f["names"], f["axis"], f["at"], f.get("shape"), f.get("normal"))  # noqa: E731
    assert [key(f) for f in view["faces"]] == [key(f) for f in display["faces"]]
    positions = b64(view, "positions", "f4", 3).astype(np.float64)
    triangles = b64(view, "indices", "u4", 3)
    owner = b64(view, "triangle_faces", "u4")
    assert view["stats"]["regions"] == 3 and view["stats"]["tetrahedra"] > 0
    unit = view["metres_per_unit"]
    for f in view["faces"]:
        mine = triangles[f["first_triangle"]:f["first_triangle"] + f["triangle_count"]]
        assert f["triangle_count"] > 0 and np.all(owner[f["first_triangle"]:f["first_triangle"] + len(mine)] == f["id"])
        pts = positions[mine].reshape(-1, 3)
        if f["axis"] is None:                    # a sloped side: one value of normal . p
            side, = [i for i, name in enumerate(TRAP_PARTS) if "pad." + name in f["names"]]
            a = np.array(TRAP[side]) * MM
            delta = np.array(TRAP[(side + 1) % len(TRAP)]) * MM - a
            normal = np.array([-delta[1], delta[0]]) / np.linalg.norm(delta)
            xy = pts[:, :2] + np.array(view["origin_m"][:2])
            assert np.max(np.abs((xy - a) @ normal)) <= 1e-6 * unit
        else:
            a = "xyz".index(f["axis"])
            assert np.allclose(pts[:, a], f["at"] * unit - view["origin_m"][a], atol=1e-6 * unit)


# ---- run ---------------------------------------------------------------------------------------------

def heat(doc, conductivity):
    doc = copy.deepcopy(doc)
    doc["name"] = "X4"
    doc["geometry"]["components"]["c"]["background"] = {"material": None}       # the layers fill the domain
    doc["materials"] = {m: {"thermal_conductivity": f"{k} W/(m K)"} for m, k in conductivity.items()}
    doc["physics"] = {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K", "z1": "301 K"}}}
    return doc


def solved(client, doc):
    reply = client.post("/api/model3d/run", json={"doc": doc, "component": "c"})
    assert reply.status_code == 200, reply.text
    status = wait(client, f"/api/model3d/runs/{reply.json()['run']}")
    assert status["status"] == "done", status
    return reply.json()["run"]


def test_run_of_layers_with_an_extrude_answers_and_balances(client):
    run = solved(client, heat(x4(), {"ma": 1.0, "mb": 0.01, "mc": 400.0}))
    values = client.get(f"/api/model3d/runs/{run}/values").json()
    assert values["mesh"]["route"] == "meshloom"
    rates = {k: v["value"] for k, v in values["heat_rate_by_selection"].items()}
    assert set(rates) == {"z0", "z1"} and values["total_source"]["value"] == 0.0
    assert rates["z1"] != 0 and abs(rates["z0"] + rates["z1"]) <= 1e-10 * abs(rates["z1"])
    assert abs(values["relative_balance_residual"]["value"]) <= 1e-10
    assert 300.0 - 1e-9 <= values["temperature_min"]["value"] and values["temperature_max"]["value"] <= 301.0 + 1e-9
    # the copper extrude carries more heat than the same slab without it would (0.01 and 1 W/(m K) in series)
    series = 1e-4 / (1e-3 / 1.0 + 1.5e-3 / 0.01)
    assert abs(rates["z1"]) > series
    surface = client.get(f"/api/model3d/runs/{run}/surface").json()
    assert len(b64(surface, "temperature", "f4")) == len(b64(surface, "positions", "f4", 3))


def test_run_with_one_conductivity_is_the_exact_linear_field(client):
    run = solved(client, heat(x4(), {"ma": 2.0, "mb": 2.0, "mc": 2.0}))
    r = model3d_api.runs.get(run).result
    z = np.asarray(r.mesh.nodes)[:, 2]
    error = float(np.max(np.abs(r.temperature - (300.0 + z / 2.5e-3))))
    values = client.get(f"/api/model3d/runs/{run}/values").json()
    rate, expected = values["heat_rate_by_selection"]["z1"]["value"], 2.0 * 1e-4 / 2.5e-3
    print(f"X4 one conductivity: max error {error:.3g} K, top rate {rate!r} W against {expected!r} W "
          f"(relative {abs(abs(rate) - expected) / expected:.3g})")
    assert error <= 1e-10
    assert abs(abs(rate) - expected) <= 1e-9 * expected
