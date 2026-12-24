# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Every shipped example, run in the workspace: the page that opens it runs it to a result, or says in a sentence that it does
not run the type.

``studio_open_documents.cjs`` checks that the pages open them. That was not enough: until 2026-12-23 ``thermal_slab.json`` opened,
and its run ended in "Studio failed unexpectedly", because a heat document on one rectangle has no named regions.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import time
from pathlib import Path

import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

from simcase import studio  # noqa: E402
from simcase.studio import app  # noqa: E402

HERE = Path(__file__).resolve().parent
STATIC = Path(studio.__file__).resolve().parent / "static"      # of the simcase under test, installed or not
NAMES = sorted(p.stem for p in (HERE.parents[1] / "examples" / "simcase").glob("*.json"))
#: the long ones, about 4 to 26 s each on the machine that wrote this
LONG = {"contact_sphere_on_block", "em_driven3d_dielectric_slab", "flow_lid_cavity", "plate_angle_ply_clamped", "shell_scordelis_lo_roof",
        "topology_cantilever3d"}
BASE = {"physics2d": "physics2d", "transient-magnetics": "magnetics2d", "plates-shells": "shell", "model3d": "model3d", "tracing": "tracing",
        "frames": "frame"}
#: how the page of a route says that it does not run a document
SAID = {"multiphysics": ("This workspace does not run ",
                         "Studio runs heat transfer and optical modes in a multiphysics model; this model also has ",
                         "This view runs one point. "),
        "plates-shells": ("Studio does not show named laminates or ply failure yet: ",),
        "model3d": ("physics.flow.solver: Studio has no bound for the 'gmres' solver yet; ",
                    "physics.sound.perforated_plates: Studio does not show the pressure on both sides of a perforated plate yet. ")}


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as c:
        yield c


@pytest.fixture(scope="module")
def routes():
    node = shutil.which("node")
    if not node:
        pytest.skip("Node.js is not installed")
    done = subprocess.run([node, str(HERE / "studio_example_routes.mjs"), str(STATIC)], capture_output=True, text=True,
                          encoding="utf-8", timeout=60)
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout)


def finish(client, url) -> dict:
    end = time.time() + 600
    while time.time() < end:
        status = client.get(url).json()
        if status["status"] not in ("running", "queued"):
            return status
        time.sleep(0.05)
    raise AssertionError(f"{url} did not finish")


def test_the_long_ones_are_examples():
    assert LONG <= set(NAMES) and len(NAMES) >= 89


@pytest.mark.parametrize("name", [pytest.param(n, marks=pytest.mark.slow) if n in LONG else n for n in NAMES])
def test_the_page_of_an_example_runs_it_or_says_that_it_does_not(client, routes, name):
    route, doc = routes[f"{name}.json"]["route"], routes[f"{name}.json"]["doc"]
    curved = route == "tracing" and any(f["type"] == "sphere" for c in doc["geometry"]["components"].values()
                                        for f in c.get("features", []))
    if (route == "model3d" or curved) and not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("3D shapes are meshed with meshloom's kernel")
    base = BASE.get(route, "multiphysics")
    # "confirmed": the user's answer to the 3D page's question before a long solve
    reply = client.post(f"/api/{base}/run", json={"doc": doc, **({"confirmed": True} if route == "model3d" else {})})
    if reply.status_code != 200:
        assert reply.status_code == 400 and reply.json()["detail"].startswith(SAID.get(route, ())), reply.text
        return
    if route != "multiphysics":
        url = f"/api/{base}/runs/{reply.json()['run']}"
        status = finish(client, url)
        assert status["status"] == "done", status
        assert client.get(f"{url}/record").json()["document"] == doc
        return
    url = f"/api/multiphysics/jobs/{reply.json()['job']}"
    status = finish(client, url)
    assert status["status"] == "done", status
    mesh = client.get(f"{url}/result").json()["mesh"]
    assert mesh["triangles"] and len(mesh["regions"]) == len(mesh["triangles"])
    assert mesh["region_names"] and set(mesh["regions"]) <= set(range(len(mesh["region_names"])))


@pytest.mark.parametrize("key", ["perforated_plates", "acoustic_screens", "bonded_sheets"])
def test_the_3d_page_says_before_the_mesh_that_it_does_not_show_a_thin_layer(key):
    """The pressure has two values on such a face, and the page's surface one node: the run would end without its record."""
    from simcase.studio import acoustics3d_runs, heat3d_runs
    from test_acoustics_moving_frame_3d import FILM, SHEET, tube
    if key == "bonded_sheets":
        doc = tube({SHEET: FILM})
    else:
        doc = json.loads((HERE.parents[1] / "examples" / "simcase" / "perforated_tube_3d.json").read_text(encoding="utf-8"))
        if key == "acoustic_screens":
            (plate,) = doc["physics"]["sound"].pop("perforated_plates").values()
            doc["physics"]["sound"][key] = {"cloth": {"between": plate["between"], "specific_acoustic_impedance": "400 Pa s/m"}}
    with pytest.raises(heat3d_runs.Refused, match="on both sides of a") as refused:
        acoustics3d_runs.read(doc, heat3d_runs.Refused)
    assert refused.value.extra["path"] == f"physics.sound.{key}" and refused.value.status == 400


def test_heat_on_named_regions_keeps_their_names(client, routes):
    job = client.post("/api/multiphysics/run", json={"doc": routes["layered_wall.json"]["doc"]}).json()["job"]
    assert finish(client, f"/api/multiphysics/jobs/{job}")["status"] == "done"
    mesh = client.get(f"/api/multiphysics/jobs/{job}/result").json()["mesh"]
    assert len(mesh["region_names"]) > 1 and set(mesh["regions"]) == set(range(len(mesh["region_names"])))


def test_a_rectangle_is_one_region(client, routes):
    job = client.post("/api/multiphysics/run", json={"doc": routes["thermal_slab.json"]["doc"]}).json()["job"]
    assert finish(client, f"/api/multiphysics/jobs/{job}")["status"] == "done"
    result = client.get(f"/api/multiphysics/jobs/{job}/result").json()
    assert result["mesh"]["region_names"] == ["domain"] and set(result["mesh"]["regions"]) == {0}
    (heat,) = result["physics"].values()
    assert heat["range"] == {"min": 280.0, "max": 315.0, "unit": "K"}
