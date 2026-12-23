# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The screen checks' run record fixtures are the run route's records (E1, M1; K5's fixtures).

studio_session_fixtures/model3d-elasticity-run-record.json and model3d-modes-run-record.json are the
/record of Studio's card 1 with Structure and with Natural frequencies (studio_structure3d_fixtures.py),
with the run id replaced. This test runs both documents through the route and asserts that each
fixture equals the fresh record, the run ids aside, so a fixture is never regenerated silently.

Post hoc (2026-12-19, after the first Linux CI run on another OpenBLAS kernel): the comparison was exact
for every value. The fixtures were made with OpenBLAS's SkylakeX kernel; with its Haswell kernel the
elastic and eigen solves round differently, and the records then differ at the 11th to 13th significant
digit. Measured over OpenBLAS's SkylakeX, Haswell, Sandybridge, Nehalem and Prescott kernels (one
thread): at most 9.2e-13 of its scale for a solve result, and 1.5e-8 of the largest entry for the float32
mode shapes (8 of 13,908 entries differ under Haswell). Since then:

- exact: every key, list length, string, integer and boolean; every float of the document and the mesh
  block; every base64 array that is not a solve result (positions, indices, faces, regions);
- a solve-derived float of ``values`` or ``surface``: |a - b| <= 1e-9 * max(|a|, |b|, S), with S the
  size of the quantity it belongs to (a vector component: the vector's length; the force imbalance:
  the largest reaction force; a relative residual: 1, as it is already relative). 1e-9 is about 1,100
  times the largest kernel difference measured;
- a solve-derived float32 array (``values``, ``displacement``, ``von_mises_stress``, ``mode_shapes``),
  decoded: max |a - b| <= 1e-6 * max |b|, about 17 float32 steps of the largest entry.

Since 2026-12-23 a mode whose inner product with the kept one is negative is turned over first, whole, because the sign of a
mode has no meaning and two of the four came out reversed on some computers (4f49b09b7b, natural frequencies of micrometre parts).
The thresholds and the kept record are unchanged.

N1 (2026-12-19): test_studio_nonlinear3d_fixtures.py compares the contact, plasticity and large-deformation
record fixtures by the same rules (``_compare``). Their surface fields ``contact_pressure``,
``equivalent_plastic_strain`` and ``stretch`` are solve results; a contact record's complementarity
residual (N m, a rounding-level number) is of the size of its largest pair contact force times the
diagonal of the surface.
"""
import base64
import json
import math
import time
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase.studio import app, model3d_api  # noqa: E402

import studio_structure3d_fixtures as fx  # noqa: E402

FIXTURES = Path(__file__).parent / "studio_session_fixtures"
CASES = {"model3d-elasticity-run-record.json": (fx.structure_card, "h3d-00000000e001"),
         "model3d-modes-run-record.json": (fx.modes_card, "h3d-00000000a001")}


@pytest.fixture
def client():
    # cleared before as well as after: a mesh another test file kept in this process would be reused, and the
    # record's mesh.reused would then differ from the fixture's (False) by test order alone
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


@pytest.mark.parametrize("name", list(CASES))
def test_the_fixture_is_the_route_s_record(client, name):
    make, run_id = CASES[name]
    reply = client.post("/api/model3d/run", json={"doc": make()})
    assert reply.status_code == 200, reply.text
    rid = reply.json()["run"]
    t0 = time.monotonic()
    while (status := client.get(f"/api/model3d/runs/{rid}").json())["status"] == "running":
        assert time.monotonic() - t0 < 600
        time.sleep(0.05)
    assert status["status"] == "done", status["error"]
    fresh = fx.rename(json.loads(client.get(f"/api/model3d/runs/{rid}/record").text), run_id)
    kept = json.loads((FIXTURES / name).read_text(encoding="utf-8"))
    # both columns are about 4 elements across and warn since 2026-12-23; the kept records are older and stay as they were
    assert [w["code"] for w in fresh.pop("warnings", [])] == ["W-P1-LOCKING"]
    signs = _align_modes(fresh, kept)
    problems, worst = [], {"f64": 0.0, "f32": 0.0}
    _compare(fresh, kept, "", kept, problems, worst)
    print(f"{name}: modes turned over {[i + 1 for i, v in enumerate(signs) if v < 0]}")
    print(f"{name}: exact apart from solve rounding {not problems}; largest solve difference "
          f"{worst['f64']:.3g} (float64, of its scale), {worst['f32']:.3g} (float32 arrays, of their largest entry)")
    assert problems == [], problems[:10]


def _align_modes(fresh, kept) -> list:
    """Turn over each mode of ``fresh`` whose inner product with the kept one is negative, whole; the signs applied. The
    record's other field of a mode is its magnitude, which has no sign."""
    if "mode_shapes" not in kept["surface"]:
        return []
    modes = len(kept["values"]["frequencies"])
    a, b = (np.frombuffer(base64.b64decode(r["surface"]["mode_shapes"]), dtype="<f4") for r in (fresh, kept))
    if a.shape != b.shape:
        return []                                       # the comparison says so
    signs = np.where(np.einsum("mi,mi->m", a.reshape(modes, -1).astype(float), b.reshape(modes, -1).astype(float)) < 0, -1, 1)
    turned = (a.reshape(modes, -1) * signs[:, None].astype("<f4")).astype("<f4")
    fresh["surface"]["mode_shapes"] = base64.b64encode(turned.tobytes()).decode("ascii")
    return signs.tolist()


@pytest.mark.parametrize("fault", ["none", "whole modes", "one entry", "one component", "one component of a turned mode", "size"])
def test_a_mode_may_be_turned_over_whole_and_nothing_else(fault):
    """The sign of a mode has no meaning (structural_modes3d); any other change of it is still a difference."""
    kept = json.loads((FIXTURES / "model3d-modes-run-record.json").read_text(encoding="utf-8"))
    fresh = json.loads(json.dumps(kept))
    shapes = np.frombuffer(base64.b64decode(kept["surface"]["mode_shapes"]), dtype="<f4").reshape(
        len(kept["values"]["frequencies"]), -1, 3).copy()
    if fault in ("whole modes", "one component of a turned mode"):
        shapes[1:3] *= -1
    if fault == "one entry":
        shapes[1].ravel()[np.argmax(np.abs(shapes[1]))] *= -1
    elif fault.startswith("one component"):
        shapes[1, :, int(np.argmin(np.abs(shapes[1]).max(axis=0)))] *= -1      # the smallest of x, y and z
    elif fault == "size":
        shapes[2] *= 1 + 1e-5
    fresh["surface"]["mode_shapes"] = base64.b64encode(shapes.tobytes()).decode("ascii")
    signs = _align_modes(fresh, kept)
    problems = []
    _compare(fresh, kept, "", kept, problems, {"f64": 0.0, "f32": 0.0})
    assert signs == ([1, -1, -1, 1] if "modes" in fault or "turned" in fault else [1, 1, 1, 1])
    assert [p[0] for p in problems] == ([] if fault in ("none", "whole modes") else [".surface.mode_shapes"])


#: the float32 arrays of a record's surface that hold a solve result (the others are mesh data)
SOLVED_ARRAYS = {"values", "displacement", "von_mises_stress", "mode_shapes",
                 "contact_pressure", "equivalent_plastic_strain", "stretch",   # N1: the nonlinear kinds' fields
                 "contact_state"}   # F1: a frictional contact record's state (0, 1, 2 per surface node)
F64, F32 = 1e-9, 1e-6


def _scale(path: str, record: dict) -> float:
    """The size of the quantity a solve-derived float belongs to (see the module docstring)."""
    if path.endswith("relative_residual"):
        return 1.0
    if path.endswith("reciprocity_residual"):
        # W1 (post hoc, 2026-12-20): |S[q, d] - S[d, q]| of a passive guide's scattering matrix, whose entries are at
        # most 1: a round-off quantity (1e-15) on the scale of 1, as a relative residual is
        return 1.0
    if ".complementarity_residual." in path or path.endswith(".complementarity_residual"):
        # N1: N m, of the contact forces times the domain diagonal; F1: also a load step's (a plain number)
        forces = [math.hypot(*c["contact_force"]["value"]) for c in record["values"]["contact"].values()]
        return max(forces, default=0.0) * _diagonal(record)
    if ".force_imbalance." in path:
        return max(math.hypot(*f["value"]) for f in record["values"].get("reaction_force_by_support", {}).values())
    return 0.0


def _diagonal(record: dict) -> float:
    """The diagonal of the record's surface positions, in metres (positions are metres from origin_m)."""
    p = np.frombuffer(base64.b64decode(record["surface"]["positions"]), dtype="<f4").reshape(-1, 3)
    return float(np.linalg.norm(p.max(axis=0) - p.min(axis=0)))


def _compare(a, b, path, record, problems, worst, vector=None):
    if type(a) is not type(b):
        problems.append((path, "type", type(a).__name__, type(b).__name__))
    elif isinstance(a, dict):
        if set(a) != set(b):
            problems.append((path, "keys", sorted(set(a) ^ set(b))))
            return
        for k in a:
            _compare(a[k], b[k], f"{path}.{k}", record, problems, worst)
    elif isinstance(a, list):
        if len(a) != len(b):
            problems.append((path, "length", len(a), len(b)))
            return
        size = math.hypot(*b) if b and all(isinstance(v, float) for v in b) else None
        for i, (x, y) in enumerate(zip(a, b)):
            _compare(x, y, f"{path}[{i}]", record, problems, worst, vector=size)
    elif isinstance(a, float) and path.startswith((".values.", ".surface.")) and not path.startswith(".values.mesh."):
        scale = max(abs(a), abs(b), vector or 0.0, _scale(path, record))
        error = abs(a - b) / scale if scale else 0.0
        worst["f64"] = max(worst["f64"], error)
        if error > F64:
            problems.append((path, "float64", a, b, error))
    elif isinstance(a, str) and path.rsplit(".", 1)[-1] in SOLVED_ARRAYS and path.startswith(".surface."):
        x = np.frombuffer(base64.b64decode(a), dtype="<f4").astype(np.float64)
        y = np.frombuffer(base64.b64decode(b), dtype="<f4").astype(np.float64)
        if x.shape != y.shape:
            problems.append((path, "shape", x.shape, y.shape))
            return
        top = float(np.abs(y).max(initial=0.0))
        error = float(np.abs(x - y).max(initial=0.0)) / top if top else float(np.abs(x - y).max(initial=0.0))
        worst["f32"] = max(worst["f32"], error)
        if error > F32:
            problems.append((path, "float32", error))
    elif a != b:
        problems.append((path, "value", str(a)[:60], str(b)[:60]))
