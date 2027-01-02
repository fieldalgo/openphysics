# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D heat run's server rules, through the routes (batch Z-server).

Pre-registered checks (fixed before implementation; never loosened):

- Z1: the server keeps the newest 10 done runs (the client keeps 10 run records), and failed or
  cancelled runs never push one out: 10 done runs with 3 failed runs among them answer probe,
  surface and ``export/surface.csv`` with 200 for all 10; an 11th done run drops run 1 (404) and
  keeps runs 2 to 11.
- Z2: at most one mesh child per server and one run at a time; a run whose mesh is kept solves
  without a child, so it runs beside a mesh job: while a mesh job runs, a run of a kept-mesh
  document answers 200, reused, and finishes with no new child process, and a run that needs a mesh
  answers 429 in the mesh job's words.
- Z3: a ValueError from ``mesh3d_from_arrays`` (the arrays of other blocks) ends the run with that
  message, not the generic "failed unexpectedly".
- Z4: ``export/cut.csv?at=`` takes a decimal number only: "1/3", "2\\n", " 2", "1_0", "nan" and
  "inf" answer 400 in the route's words; "2", "2.5", "1e0" and "-0" answer 200 with the header line
  ``# cut plane: z = <at> mm (<at_m> m)``.
- Z4b: one bounded number reader for the cut export's ``at``, POST /cut's ``at`` and POST /probe's
  ``point``, applied to the number's text (the query text; ``str`` of the JSON reader's number, which
  is a ``Decimal`` or an ``int``) before any ``Fraction`` is built: ASCII digits only, at most 64
  characters, and a power of ten (the written exponent plus the place of the leading significant
  digit) from -300 to 300. Out of range answers 400 "<what>: the number is out of range (at most 64
  characters, with a power of ten from -300 to 300)": export ``at`` = 1e400, -1e400, 1e999999999,
  1e3000000 and a 65-character decimal; POST /cut ``at`` 1e400 and a 70-digit integer; POST /probe
  ``point`` [1e400, 0, 0]; no ``Fraction`` is built for any of them. Non-ASCII digits (``５０５``,
  ``٥٠٥``) keep the not-a-decimal words; JSON NaN, Infinity and a 1001-digit integer keep the JSON
  reader's 400. 1e300 and 0.001e303 (power 300) are read and answer the "outside the mesh" 400; 1e301
  is out of range; none answers 500.
"""
import json
import time
from pathlib import Path

import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase.studio import app, heat3d_runs, mesh3d_jobs, model3d_api  # noqa: E402

STATIC = Path(model3d_api.__file__).parent / "static"
WAIT = 300.0
AT_WORDS = "at: the cut plane's position, a number in the component's length unit"
RANGE = ": the number is out of range (at most 64 characters, with a power of ten from -300 to 300)"


def e1(top="301 K", *, features=None, fixed=None):
    """E1 (three slab layers, the extrude route), as in test_studio_heat3d_run.py."""
    feats = features or [{"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "a", "thickness": 1, "material": "lower"}, {"name": "b", "thickness": 0.5, "material": "core"},
        {"name": "c", "thickness": 1, "material": "upper"}]}]
    return {"openphysics": "0.3", "name": "E1",
            "geometry": {"version": 1, "components": {"pkg": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 2.5},
                "background": {"material": None}, "features": feats}}},
            "materials": {"lower": {"thermal_conductivity": "1 W/(m K)"},
                          "core": {"thermal_conductivity": "0.01 W/(m K)"},
                          "upper": {"thermal_conductivity": "1 W/(m K)"}},
            "physics": {"heat": {"type": "thermal.steady3d", "check_resolution": False,
                                 "prescribed_temperature": fixed or {"z0": "300 K", "z1": top}}},
            "mesh": {"element_size": "0.8 mm"}}


def unanchored():
    """Two separate boxes and a fixed temperature on x0 only: B has none, so the solve step fails."""
    boxes = [{"name": "A", "type": "box", "xmin": 0, "xmax": 4, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 2.5,
              "material": "lower"},
             {"name": "B", "type": "box", "xmin": 6, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 2.5,
              "material": "upper"}]
    return e1(features=boxes, fixed={"x0": "300 K"})


def card(size):
    doc = json.loads((STATIC / "model3d-layer-stack-3d.json").read_text(encoding="utf-8"))
    doc["mesh"]["element_size"] = size
    doc["physics"]["heat"]["check_resolution"] = False
    return doc


@pytest.fixture
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def wait(client, url, limit=WAIT):
    t0 = time.monotonic()
    while True:
        status = client.get(url).json()
        if status["status"] != "running":
            return status
        assert time.monotonic() - t0 < limit, status
        time.sleep(0.05)


def run(client, doc, expect="done"):
    reply = client.post("/api/model3d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    status = wait(client, f"/api/model3d/runs/{reply.json()['run']}")
    assert status["status"] == expect, status
    return reply.json()["run"], status


def answers(client, run_id):
    """The status codes of the probe, surface and surface.csv routes of a run."""
    return (client.post(f"/api/model3d/runs/{run_id}/probe", json={"point": [5, 5, 1.2]}).status_code,
            client.get(f"/api/model3d/runs/{run_id}/surface").status_code,
            client.get(f"/api/model3d/runs/{run_id}/export/surface.csv").status_code)


def test_z1_ten_done_runs_stay_answerable(client):
    done = []
    for i in range(10):
        done.append(run(client, e1(f"{301 + i} K"))[0])
        if i in (2, 5, 8):                                  # failed runs among them
            run(client, unanchored(), expect="error")
    codes = {i + 1: answers(client, r) for i, r in enumerate(done)}
    print("Z1 10 done + 3 failed:", codes)
    assert all(c == (200, 200, 200) for c in codes.values()), codes
    done.append(run(client, e1("320 K"))[0])                # the 11th done run
    after = {i + 1: answers(client, r) for i, r in enumerate(done)}
    print("Z1 after an 11th:", after)
    assert after[1] == (404, 404, 404)
    assert all(after[i] == (200, 200, 200) for i in range(2, 12)), after


def test_z2_a_kept_mesh_run_beside_a_mesh_job(client):
    kept = e1()
    run(client, kept)                                       # E1's mesh is now kept
    slow = client.post("/api/model3d/mesh", json={"doc": card("11 um")}).json()
    try:
        assert slow["status"] == "running", slow
        started = model3d_api.jobs.processes_started
        reply = client.post("/api/model3d/run", json={"doc": e1("305 K")})
        assert reply.status_code == 200 and reply.json()["reused"] is True, reply.text
        status = wait(client, f"/api/model3d/runs/{reply.json()['run']}")
        assert status["status"] == "done" and model3d_api.jobs.processes_started == started, status
        assert client.get(f"/api/model3d/jobs/{slow['job']}").json()["status"] == "running"
        other = card("20 um")
        other["physics"] = {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"}}}
        needs = client.post("/api/model3d/run", json={"doc": other})
        assert needs.status_code == 429 and needs.json()["detail"] == mesh3d_jobs.BUSY, needs.text
    finally:
        client.post(f"/api/model3d/jobs/{slow['job']}/cancel")


def test_z3_a_value_error_from_the_arrays_keeps_its_words(client, monkeypatch):
    words = "these mesh arrays were made from other geometry and mesh blocks than the document's"

    def refuse(*args, **kwargs):
        raise ValueError(words)
    monkeypatch.setattr(heat3d_runs, "mesh3d_from_arrays", refuse)
    _, status = run(client, e1(), expect="error")
    print("Z3 error:", status["error"])
    assert status["error"] == {"message": words, "code": None}


def test_z4_the_cut_export_takes_a_decimal_number_only(client):
    run_id, _ = run(client, e1())
    url = f"/api/model3d/runs/{run_id}/export/cut.csv"
    for at in ("1/3", "2\n", " 2", "1_0", "nan", "inf"):
        reply = client.get(url, params={"axis": "z", "at": at})
        print("Z4", repr(at), reply.status_code)
        assert reply.status_code == 400 and reply.json()["detail"] == AT_WORDS, (at, reply.text)
    for at in ("2", "2.5", "1e0", "-0"):
        reply = client.get(url, params={"axis": "z", "at": at})
        assert reply.status_code == 200, (at, reply.text)
        line = reply.text.splitlines()[0]
        print("Z4", repr(at), reply.status_code, line)
        assert line.startswith(f"# cut plane: z = {at} mm (") and line.endswith(" m)"), line


def test_z4b_one_bounded_number_reader_for_cut_export_and_probe(client, monkeypatch):
    run_id, _ = run(client, e1())
    url = f"/api/model3d/runs/{run_id}"

    def export(at):
        return client.get(f"{url}/export/cut.csv", params={"axis": "z", "at": at})

    def post(route, body):
        return client.post(f"{url}/{route}", content=body.encode("ascii"),
                           headers={"Content-Type": "application/json"})

    def built(*args, **kwargs):
        raise AssertionError("a Fraction was built for an out-of-range number")
    with monkeypatch.context() as m:
        m.setattr(heat3d_runs, "Fraction", built)
        refused = {f"export {at[:24]!r}": export(at) for at in
                   ("1e400", "-1e400", "1e999999999", "1e3000000", "1." + "0" * 63, "1e301")}
        refused["cut 1e400"] = post("cut", '{"axis": "z", "at": 1e400}')
        refused["cut 70 digits"] = post("cut", '{"axis": "z", "at": ' + "9" * 70 + "}")
        refused["probe 1e400"] = post("probe", '{"point": [1e400, 0, 0]}')
        for name, reply in refused.items():
            print("Z4b", name, reply.status_code, reply.text[:120])
        for name, reply in refused.items():
            what = "point" if name.startswith("probe") else "at"
            assert reply.status_code == 400 and reply.json()["detail"] == what + RANGE, (name, reply.text)
        for at in ("\uff15\uff10\uff15", "\u0665\u0660\u0665"):
            reply = export(at)
            print("Z4b export", ascii(at), reply.status_code, reply.text[:120])
            assert reply.status_code == 400 and reply.json()["detail"] == AT_WORDS, (at, reply.text)
        for body in ('{"axis": "z", "at": NaN}', '{"axis": "z", "at": Infinity}',
                     '{"axis": "z", "at": ' + "9" * 1001 + "}"):
            reply = post("cut", body)
            print("Z4b cut", body[:30], reply.status_code, reply.text[:120])
            assert reply.status_code == 400 and reply.json()["detail"].startswith("the request is not readable JSON"), \
                reply.text
    for at in ("1e300", "0.001e303"):
        reply = export(at)
        print("Z4b export", at, reply.status_code, reply.text[:120])
        assert reply.status_code == 400 and reply.json()["detail"].startswith(f"cut z = {at} mm is outside the mesh"), \
            reply.text
    reply = post("probe", '{"point": [1e300, 0, 0]}')
    print("Z4b probe 1e300", reply.status_code, reply.text[:120])
    assert reply.status_code == 200 and reply.json()["ok"] is False, reply.text
    assert post("cut", '{"axis": "z", "at": 1.2}').status_code == 200
    assert export("2").status_code == 200
