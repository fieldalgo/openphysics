# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The record fixture of Studio's 3D explicit dynamics run: the route's record of a soft block pressed onto a rigid
plane at kappa = 0.05 (contact, the penetration warning), read by the page's checks (studio_model3d_explicit.cjs).

The block is meshed on the extrude route (meshine.extrude, deterministic arithmetic), so the fixture is the route's own
record with no stored mesh. Run ids and timings are not compared.

    python tests/simcase/studio_explicit3d_fixtures.py --write     # once, under OPENBLAS_CORETYPE=SkylakeX
"""
from __future__ import annotations

import base64
import copy
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
FIXTURES = HERE / "studio_session_fixtures"
RECORD = FIXTURES / "model3d-explicit-dynamics3d-run-record.json"
F64_TOL, F32_TOL = 1e-9, 1e-6
MAX_BYTES = 2_000_000
RUBBER = {"youngs_modulus": "1 MPa", "poisson_ratio": 0.3, "mass_density": "1000 kg/m^3"}


def document() -> dict:
    """A soft 20 x 20 x 10 mm block pushed down at 0.5 m/s onto a plane under z0, at a low penalty factor."""
    physics = {"type": "mechanics.explicit_dynamics3d", "prescribed_velocity": {"z1": {"z": "-0.5 m/s"}},
               "contact": {"floor": {"boundary": "z0",
                                     "rigid_plane": {"point": ["0 mm", "0 mm", "-0.001 mm"], "normal": [0, 0, 1]}}},
               "contact_penalty_factor": 0.05}
    return {"openphysics": "0.3", "name": "Pressed block (explicit)",
            "geometry": {"version": 1, "components": {"body": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 20, "zmin": 0, "zmax": 10},
                "background": {"material": None},
                "features": [{"name": "block", "type": "layers", "z0": 0,
                              "layers": [{"name": "rubber", "thickness": 10, "material": "rubber"}]}]}}},
            "materials": {"rubber": dict(RUBBER)}, "physics": {"solid": physics},
            "study": {"type": "transient", "time": {"unit": "s", "values": [k * 1e-4 for k in range(41)]}},
            "mesh": {"element_size": "5 mm"}}


def fresh_record() -> dict:
    from fastapi.testclient import TestClient
    from simcase.studio import app
    with TestClient(app) as client:
        run_id = client.post("/api/model3d/run", json={"doc": copy.deepcopy(document())}).json()["run"]
        while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
            time.sleep(0.05)
        assert status["status"] == "done", status
        return client.get(f"/api/model3d/runs/{run_id}/record").json()


def _f32(b64):
    return np.frombuffer(base64.b64decode(b64), dtype="<f4").astype(np.float64)


def _strip(record):
    out = copy.deepcopy(record)
    for part in (out, out["values"], out["surface"]):
        part.pop("run", None)
    out["values"].pop("timing", None)
    return out


B64 = ("values", "displacement", "displacement_magnitude", "contact_force_magnitude")


def _walk(got, want, where, problems, worst, scale=None):
    """Numbers within F64_TOL of their scale (a list's largest entry, or the number); everything else exact."""
    if isinstance(want, dict):
        if set(got) != set(want):
            problems.append(f"{where}: keys")
            return
        for k in want:
            _walk(got[k], want[k], f"{where}.{k}", problems, worst, scale)
    elif isinstance(want, list):
        if not isinstance(got, list) or len(got) != len(want):
            problems.append(f"{where}: length")
            return
        nums = [abs(v) for v in want if isinstance(v, (int, float)) and not isinstance(v, bool)]
        s = max(nums) if nums else scale
        for i, (g, w) in enumerate(zip(got, want)):
            _walk(g, w, f"{where}[{i}]", problems, worst, s)
    elif isinstance(want, float) or (isinstance(want, int) and not isinstance(want, bool) and isinstance(got, float)):
        s = max(abs(want), scale or 0.0, 1e-300)
        worst[0] = max(worst[0], abs(float(got) - float(want)) / s)
    elif got != want:
        problems.append(f"{where}: {got!r} != {want!r}")


def compare(got, want):
    """``(problems, worst float64, worst float32)``: the surface and kept instants' float32 arrays within 1e-6 of their
    largest entry; float64 numbers within 1e-9 of their scale; the rest (the document, labels, counts, indices,
    interpolated flags and the warnings' codes) exact."""
    got, want = _strip(got), _strip(want)
    problems, w64, w32 = [], [0.0], 0.0
    pairs = [(got["surface"], want["surface"])] + list(zip(got["steps"], want["steps"]))
    if len(got["steps"]) != len(want["steps"]):
        problems.append("steps: length")
    for g, w in pairs:
        for name in B64:
            if name in w:
                a, b = _f32(g.pop(name)), _f32(w.pop(name))
                if a.shape != b.shape:
                    problems.append(f"{name}: shape")
                    continue
                w32 = max(w32, float(np.abs(a - b).max() / max(np.abs(b).max(), 1e-300)))
    for code in ("message",):            # a warning's words carry its numbers: compared by code and path
        for part in (got, want):
            for row in part["values"].get("warnings", []) + part.get("warnings", []):
                row.pop(code, None)
    _walk(got, want, "record", problems, w64)
    return problems, w64[0], w32


def main(argv):
    if argv == ["--write"]:
        FIXTURES.mkdir(exist_ok=True)
        RECORD.write_text(json.dumps(fresh_record(), separators=(",", ":")), encoding="utf-8")
        print(f"wrote {RECORD} ({RECORD.stat().st_size} bytes)")
        return 0
    problems, w64, w32 = compare(fresh_record(), json.loads(RECORD.read_text(encoding="utf-8")))
    print(f"float64 {w64:.2e}, float32 {w32:.2e}; problems {problems[:5]}")
    return 1 if problems or w64 > F64_TOL or w32 > F32_TOL else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
