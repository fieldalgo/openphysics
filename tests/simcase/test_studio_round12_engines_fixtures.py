# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The round-twelve engines' run record fixtures are the run route's records (R12, S4), solved on stored meshes.

studio_session_fixtures/model3d-narrow-duct-run-record.json and model3d-topology-run-record.json are the /record of
the documents (n1) and (t1) of model3d-round12-documents.json, solved on the stored meshes beside them
(``model3d-<name>-mesh.npz``: the mesh job's own files, made once on Linux), which the test puts in the kept meshes
through the job's reader so that Run reuses them. ``write`` made them once; a fixture is never regenerated silently.
On 2026-12-23 the topology record gained its ``warnings``, and nothing else: that run ends at its iteration limit without
converging, and since W-ITERATION-LIMIT the record says so.
Each test's client clears the kept meshes and runs before and after (order-independent, as fixed in 2ac4ab3ed).

Pre-registered rules (those of test_studio_structure3d_fixtures.py): exact apart from solve results; a solve-derived
float64 within 1e-9 of its scale; a solve-derived float32 array within 1e-6 of its largest entry. Each passes under
SkylakeX, Haswell, Sandybridge, Nehalem and Prescott with one thread.
"""
import base64
import copy
import json
import sys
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
DOCUMENTS = json.loads((FIXTURES / "model3d-round12-documents.json").read_text(encoding="utf-8"))
CASES = {"model3d-narrow-duct-run-record.json": ("narrow", "h3d-00000000d001"),
         "model3d-topology-run-record.json": ("topology", "h3d-00000000d002")}
#: packed per-entry arrays: name -> the kind of each packed field, in order
PACKED = {"frequency_fields": ("float32", "phase", "level")}
#: single solve-derived float32 arrays of these records (beside the rules' own)
SINGLE = ("values", "filtered_density", "design_density", "displacement_magnitude")
F32 = rules.F32


def make(name):
    return lambda: copy.deepcopy(DOCUMENTS[CASES[name][0]])


@pytest.fixture
def client():
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def _f32(text):
    return np.frombuffer(base64.b64decode(text), dtype="<f4").astype(np.float64)


def _float32(x, y):
    top = float(np.abs(y).max(initial=0.0))
    d = float(np.abs(x - y).max(initial=0.0))
    return d / top if top else d


def _phase(x, y):
    if not np.array_equal(np.isnan(x), np.isnan(y)):
        return np.inf
    keep = ~np.isnan(y)
    d = (x[keep] - y[keep] + 180.0) % 360.0 - 180.0
    return float(np.abs(d).max(initial=0.0)) / 180.0


def _level(x, y):
    if not np.array_equal(np.isnan(x), np.isnan(y)):
        return np.inf
    keep = ~np.isnan(y)
    return _float32(x[keep], y[keep])


def compare(fresh, kept):
    """``(problems, worst)``: the rules' comparison of everything but this module's solve arrays, then those."""
    a, b = copy.deepcopy(fresh), copy.deepcopy(kept)
    problems, worst = [], {"f64": 0.0, "f32": 0.0}
    pulled = {}
    for name in list(b["surface"]):
        if name in PACKED or name in SINGLE:
            pulled[name] = (a["surface"].pop(name, None), b["surface"].pop(name))
    rules._compare(a, b, "", b, problems, worst)
    rule = {"float32": _float32, "phase": _phase, "level": _level}
    for name, (x, y) in pulled.items():
        if x is None:
            problems.append((name, "missing"))
            continue
        x, y = _f32(x), _f32(y)
        if x.shape != y.shape:
            problems.append((name, "shape", x.shape, y.shape))
            continue
        if name in SINGLE:
            error = _float32(x, y)
            worst["f32"] = max(worst["f32"], error)
            if error > F32:
                problems.append((name, "float32", error))
            continue
        kinds = PACKED[name]
        entries = len(b["values"]["frequencies"])
        x, y = x.reshape(entries, len(kinds), -1), y.reshape(entries, len(kinds), -1)
        for k, kind in enumerate(kinds):
            error = rule[kind](x[:, k, :].ravel(), y[:, k, :].ravel())
            worst["f32"] = max(worst["f32"], error)
            if error > F32:
                problems.append((f"{name}[{k}]", kind, error))
    return problems, worst


@pytest.mark.parametrize("name", list(CASES))
def test_the_fixture_is_the_route_s_record(client, name):
    fresh = nf.fresh_record(client, make(name), CASES[name][1], fx.mesh_path(name))
    kept = json.loads((FIXTURES / name).read_text(encoding="utf-8"))
    # the topology document's mesh is coarse and its run says so since 2026-12-23, of the starting shape before the run and
    # of the final design after it; the kept record is older than these warnings
    found = [w for w in fresh.get("warnings", []) if w["code"] == "W-P1-LOCKING"]
    said = ["final design, which bends" in w["message"] for w in found]
    assert said == ([False, True] if name == "model3d-topology-run-record.json" else [])
    if found:
        fresh["warnings"] = [w for w in fresh["warnings"] if w not in found]
    problems, worst = compare(fresh, kept)
    print(f"{name}: exact apart from solve rounding {not problems}; largest solve difference "
          f"{worst['f64']:.3g} (float64, of its scale), {worst['f32']:.3g} (float32 arrays, of their largest entry)")
    assert problems == [], problems[:10]


def write():
    """Make the stored meshes and the fixtures once (Linux): ``python tests/simcase/test_studio_round12_engines_fixtures.py``."""
    client = TestClient(app)
    try:
        for name in CASES:
            fx.write_mesh(make(name)(), fx.mesh_path(name))
            record = nf.fresh_record(client, make(name), CASES[name][1], fx.mesh_path(name))
            (FIXTURES / name).write_text(json.dumps(record, ensure_ascii=True, allow_nan=False, separators=(",", ":")),
                                         encoding="utf-8")
            model3d_api.jobs.kept.clear()
            model3d_api.runs.runs.clear()
    finally:
        model3d_api.runs.shutdown()
        model3d_api.jobs.shutdown()


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).parent))
    write()
