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
LONG = {"contact_sphere_on_block", "em_actuated_beam", "em_driven3d_dielectric_slab", "em_driven3d_inductive_window",
        "em_driven3d_matched_layer", "flow_lid_cavity", "plate_angle_ply_clamped", "published_piezoelectric_strip",
        "published_strip_load_consolidation", "published_taylor_cylinder", "shell_scordelis_lo_roof",
        "topology_cantilever3d"}
#: examples whose kept mesh or record is above Studio's bound for their kind: the page says so after the mesh step (about 20 s),
#: in the kind's refusal (code, path), and names the Python API that runs them
ABOVE_BOUND = {"moving_conductor3d_falling_magnet": ("E-MESH-COUNT", "mesh.element_size"),
               "published_square_cylinder_shedding": ("E-MESH-COUNT", "study.time.values")}
BASE = {"physics2d": "physics2d", "transient-magnetics": "magnetics2d", "plates-shells": "shell", "model3d": "model3d", "tracing": "tracing",
        "frames": "frame"}
#: the keys of mechanics.plasticity3d documents that Studio refuses by name, as the examples write them
PLASTIC_MODELS = ("cycle.model", "triaxial.load_cases", "load.load_cases")
#: how the page of a route says that it does not run a document
SAID = {"multiphysics": ("This workspace does not run ",
                         "Studio runs heat transfer and optical modes in a multiphysics model; this model also has ",
                         "Studio runs a 3D multiphysics model whose physics are electric.steady3d, thermal.steady3d and "
                         "mechanics.thermoelastic3d; this model also has ",
                         "This view runs one point. "),
        "plates-shells": ("Studio does not show named laminates or ply failure yet: ",),
        "model3d": ("physics.flow.solver: Studio has no bound for the 'gmres' solver yet; ",
                    *(f"physics.{key}: Studio runs J2 plasticity along one load path; " for key in PLASTIC_MODELS)),
        # the resolved wall model (thermoviscous_slit, thermoviscous_microphone_gap) runs from Python and the command line
        "physics2d": ('physics.sound.wall_model: Studio\'s 2D page runs acoustics.thermoviscous2d with wall_model "boundary_layer"',)}
#: the 3D examples that the 3D page does not run, each with what it says
NOT_ON_THE_3D_PAGE = {"bolted_plates": "The 3D model does not run a document with bolts yet. Run it with simcase run.",
                      "circuit_board_cooling": 'mesh.element_type: "hexahedron" is meshed and solved by simcase.run only '
                                               "(simcase.build_hexahedra3d gives the grid); this mesh is of tetrahedra",
                      "motor_bracket_modes": "The 3D model does not run a document with connections yet. Run it with simcase run."}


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
    base = BASE[route] if route != "multiphysics" else route        # a new page has its route added to BASE
    # "confirmed": the user's answer to the 3D page's question before a long solve
    reply = client.post(f"/api/{base}/run", json={"doc": doc, **({"confirmed": True} if route == "model3d" else {})})
    if name in NOT_ON_THE_3D_PAGE:
        assert (route, reply.status_code, reply.json()["detail"]) == ("model3d", 400, NOT_ON_THE_3D_PAGE[name])
        return
    if reply.status_code != 200:
        assert reply.status_code == 400 and reply.json()["detail"].startswith(SAID.get(route, ())), reply.text
        return
    if route != "multiphysics":
        url = f"/api/{base}/runs/{reply.json()['run']}"
        status = finish(client, url)
        if name in ABOVE_BOUND:
            # the 2D page's run ends "failed" with the refusal's words in "detail"; the others "error" and "message"
            ended, words = ("failed", "detail") if base == "physics2d" else ("error", "message")
            assert status["status"] == ended, status
            assert (status["error"]["code"], status["error"]["path"]) == ABOVE_BOUND[name], status["error"]
            assert "simcase.run" in status["error"][words]
            return
        assert status["status"] == "done", status
        assert client.get(f"{url}/record").json()["document"] == doc
        return
    url = f"/api/multiphysics/jobs/{reply.json()['job']}"
    status = finish(client, url)
    assert status["status"] == "done", status
    mesh = client.get(f"{url}/result").json()["mesh"]
    assert mesh["triangles"] and len(mesh["regions"]) == len(mesh["triangles"])
    assert mesh["region_names"] and set(mesh["regions"]) <= set(range(len(mesh["region_names"])))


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
