# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The moving-conductor run record fixtures are the run route's records, solved on stored meshes.

studio_session_fixtures/model3d-moving-sphere-run-record.json and model3d-moving-plate-run-record.json are the /record
of examples/simcase/moving_conductor3d_rotating_sphere.json and moving_conductor3d_plate_under_coil.json as shipped,
solved on the stored meshes beside them (``model3d-moving-<name>-mesh.npz``: the mesh job's own files, made once on
Linux), which the test puts in the kept meshes through the job's reader so that Run reuses them. ``write`` made them
once; a fixture is never regenerated silently.

Pre-registered rules (those of test_studio_structure3d_fixtures.py): exact apart from solve results; a solve-derived
float64 within 1e-9 of its scale (a vector's entries of the vector's length); a solve-derived float32 array within
1e-6 of its largest entry.
"""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase.studio import app, model3d_api  # noqa: E402

import studio_nonlinear3d_fixtures as fx  # noqa: E402
import test_studio_nonlinear3d_fixtures as nf  # noqa: E402
import test_studio_structure3d_fixtures as rules  # noqa: E402

FIXTURES = Path(__file__).parent / "studio_session_fixtures"
EXAMPLES = Path(__file__).parents[2] / "examples" / "simcase"
CASES = {"model3d-moving-sphere-run-record.json": ("moving_conductor3d_rotating_sphere.json", "h3d-00000000d001"),
         "model3d-moving-plate-run-record.json": ("moving_conductor3d_plate_under_coil.json", "h3d-00000000d002")}
#: the record's solve-derived float32 arrays at the surface
SINGLE = ("values", "magnetic_flux_density_magnitude", "current_density_magnitude", "joule_power_density", "speed",
          "magnetic_peclet_number")


def make(name):
    return lambda: json.loads((EXAMPLES / CASES[name][0]).read_text(encoding="utf-8"))


@pytest.fixture
def client():
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def compare(fresh, kept):
    """``(problems, worst)``: the rules' comparison of everything but the field arrays, then those (float32 rule)."""
    a, b = copy.deepcopy(fresh), copy.deepcopy(kept)
    problems, worst = [], {"f64": 0.0, "f32": 0.0}
    pulled = {name: (a["surface"].pop(name, None), b["surface"].pop(name)) for name in list(b["surface"])
              if name in SINGLE}
    rules._compare(a, b, "", b, problems, worst)
    for name, (x, y) in pulled.items():
        if x is None:
            problems.append((name, "missing"))
            continue
        x, y = rules_f32(x), rules_f32(y)
        if x.shape != y.shape:
            problems.append((name, "shape", x.shape, y.shape))
            continue
        top = float(np.abs(y).max(initial=0.0))
        error = float(np.abs(x - y).max(initial=0.0)) / top if top else float(np.abs(x - y).max(initial=0.0))
        worst["f32"] = max(worst["f32"], error)
        if error > rules.F32:
            problems.append((name, "float32", error))
    return problems, worst


def rules_f32(text):
    import base64
    return np.frombuffer(base64.b64decode(text), dtype="<f4").astype(np.float64)


def _check(client, name):
    fresh = nf.fresh_record(client, make(name), CASES[name][1], fx.mesh_path(name))
    kept = json.loads((FIXTURES / name).read_text(encoding="utf-8"))
    problems, worst = compare(fresh, kept)
    print(f"{name}: exact apart from solve rounding {not problems}; largest solve difference "
          f"{worst['f64']:.3g} (float64, of its scale), {worst['f32']:.3g} (float32 arrays, of their largest entry)")
    assert problems == [], problems[:10]


def test_the_sphere_fixture_is_the_route_s_record(client):
    _check(client, "model3d-moving-sphere-run-record.json")


@pytest.mark.slow
def test_the_plate_fixture_is_the_route_s_record(client):
    _check(client, "model3d-moving-plate-run-record.json")


def _write_mesh(doc, path):
    """``fx.write_mesh`` with the component named, as Run names it: the builder route (a sphere in a box) needs it."""
    import json as _json
    import tempfile

    from simcase.studio import mesh3d_jobs

    class Pipe:
        def __init__(self):
            self.messages = []

        def send(self, message):
            self.messages.append(message)

        def close(self):
            pass

    component = mesh3d_jobs.estimate(doc, None)["component"]
    with tempfile.TemporaryDirectory() as tmp:
        pipe = Pipe()
        mesh3d_jobs.child(doc, component, tmp, pipe)
        assert pipe.messages[-1] == ("done", None), pipe.messages[-1]
        out = Path(tmp)
        stored = {f"job/{n}": np.load(out / f"{n}.npy", allow_pickle=False) for n in mesh3d_jobs.ARRAYS}
        with np.load(out / mesh3d_jobs.MESH, allow_pickle=False) as f:
            stored.update({f"mesh/{k}": f[k] for k in f.files})
        summary = _json.loads((out / mesh3d_jobs.SUMMARY).read_text(encoding="utf-8"))
        stored["summary"] = np.frombuffer(_json.dumps(summary, sort_keys=True).encode("utf-8"), dtype=np.uint8)
    np.savez_compressed(path, **stored)


def write():
    """Make the stored meshes and the fixtures once (Linux): ``python tests/simcase/test_studio_moving_conductor3d_fixtures.py``."""
    client = TestClient(app)
    try:
        for name in CASES:
            _write_mesh(make(name)(), fx.mesh_path(name))
            record = nf.fresh_record(client, make(name), CASES[name][1], fx.mesh_path(name))
            (FIXTURES / name).write_text(json.dumps(record, ensure_ascii=True, allow_nan=False, separators=(",", ":")),
                                         encoding="utf-8")
            model3d_api.jobs.kept.clear()
            model3d_api.runs.runs.clear()
    finally:
        model3d_api.runs.shutdown()
        model3d_api.jobs.shutdown()


if __name__ == "__main__":
    write()
