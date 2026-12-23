# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The record fixture of Studio's transient 2D flow (P7): the flow adapter's record (``physics2d_flow.record``) of
the shipped start-up channel over its first 20 steps (0.025 s), solved through the public simcase API
(``simcase.solve_transient_flow2d``) on a stored region mesh, so a mesher's result on another platform does not change
the comparison. ``result_sha256`` (engine bits) is not part of the fixture.

    python tests/simcase/studio_physics2d_transient_fixtures.py --write     # once, under OPENBLAS_CORETYPE=SkylakeX
"""
from __future__ import annotations

import base64
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import studio_magnetics2d_fixtures as mfx  # noqa: E402  (save_mesh, load_mesh)

FIXTURES = HERE / "studio_session_fixtures"
MESH = FIXTURES / "physics2d-transient-startup-mesh.npz"
RECORD = FIXTURES / "physics2d-transient-startup-run-record.json"
F64_TOL, F32_TOL = 1e-9, 1e-6
MAX_BYTES = 2_000_000
STEPS, DT = 20, 0.025


def case() -> dict:
    doc = json.loads((HERE.parents[1] / "examples" / "simcase" / "transient_channel_startup.json").read_text("utf-8"))
    doc["study"]["time"]["values"] = [round(DT * i, 10) for i in range(STEPS + 1)]
    return doc


def fresh_record() -> dict:
    import simcase
    from simcase import Document
    from simcase.studio import physics2d_flow
    doc = Document.from_dict(case())
    doc.validate()
    mesh, region_materials = mfx.load_mesh(MESH)
    result = simcase.solve_transient_flow2d(doc, (mesh, region_materials))
    return json.loads(json.dumps(physics2d_flow.record(result)))


def _f32(b64):
    return np.frombuffer(base64.b64decode(b64), dtype="<f4").astype(float)


def _rel32(a, b):
    a, b = _f32(a), _f32(b)
    return float(np.abs(a - b).max() / max(float(np.abs(b).max()), 1e-300)) if b.size else 0.0


def _rel64(a, b, scale):
    return abs(float(a) - float(b)) / max(scale, 1e-300)


#: the value rows that are normalized residuals, round-off by nature (about 1e-12 and 1e-16)
RESIDUALS = ("Newton residual (normalized, end of the step)", "Mass balance residual")


def compare(got, want, residual_scale=None):
    """``(problems, worst float64, worst float32)``. Exact: the mesh, the times, the descriptions, the labels and
    units. Float32 maps (every kept instant) within 1e-6 of their largest entry; float64 numbers within 1e-9 of their
    scale (a boundary column's or a history series' largest entry over the run, a value's own size), as registered.

    ``residual_scale`` (post hoc, 2026-12-23, after the registered comparison failed under four of five kernels):
    the normalized residuals (``RESIDUALS``) are measured against this scale (1, their normalization) instead of their
    own size, which is round-off and differs between kernels by its own size. Never used for the registered verdict."""
    problems, w64, w32 = [], 0.0, 0.0
    for key in ("mesh", "time", "default_field"):
        if got[key] != want[key]:
            problems.append(key)
    strip = lambda fs: [{k: v for k, v in f.items() if k not in ("values", "scale")} for f in fs]  # noqa: E731
    if strip(got["fields"]) != strip(want["fields"]):
        problems.append("fields")
    if {k: v for k, v in got["vector"].items() if k != "values"} != {k: v for k, v in want["vector"].items() if k != "values"}:
        problems.append("vector")
    if problems:
        return problems, w64, w32
    for g, w in zip(got["fields"], want["fields"]):
        w64 = max(w64, _rel64(g["scale"], w["scale"], abs(w["scale"])))
    gs, ws = got["steps"], want["steps"]
    for name, maps in ws["fields"].items():
        for a, b in zip(gs["fields"][name], maps):
            w32 = max(w32, _rel32(a, b))
    for a, b in zip(gs["vector"], ws["vector"]):
        w32 = max(w32, _rel32(a, b))
    columns = [c["key"] for c in want["boundary"]["columns"]]
    if got["boundary"]["columns"] != want["boundary"]["columns"] or got["boundary"]["note"] != want["boundary"]["note"]:
        problems.append("boundary")
    for col in columns:
        every = [r[col] for rows in ws["boundary_rows"] for r in rows if r[col] is not None]
        scale = max((abs(v) for v in every), default=0.0)
        for grows, wrows in zip(gs["boundary_rows"], ws["boundary_rows"]):
            for g, w in zip(grows, wrows):
                if g["name"] != w["name"] or (g[col] is None) != (w[col] is None):
                    problems.append(f"boundary.{col}")
                elif w[col] is not None:
                    w64 = max(w64, _rel64(g[col], w[col], scale))
    for gvals, wvals in zip(gs["values"], ws["values"]):
        for g, w in zip(gvals, wvals):
            if g[0] != w[0] or g[2] != w[2]:
                problems.append(f"values.{w[0]}")
            elif isinstance(w[1], float):
                scale = residual_scale if residual_scale is not None and w[0] in RESIDUALS else abs(w[1])
                w64 = max(w64, _rel64(g[1], w[1], scale))
            elif g[1] != w[1]:
                problems.append(f"values.{w[0]}")
    if len(got["history"]) != len(want["history"]):
        problems.append("history")
    for gh, wh in zip(got["history"], want["history"]):
        if {k: v for k, v in gh.items() if k != "series"} != {k: v for k, v in wh.items() if k != "series"} or \
                [s["name"] for s in gh["series"]] != [s["name"] for s in wh["series"]]:
            problems.append("history")
            continue
        for g, w in zip(gh["series"], wh["series"]):
            # the Newton residual's history is a residual (RESIDUALS): its own size as registered, else on 1
            residual = wh.get("log") and residual_scale is not None
            scale = residual_scale if residual else max(abs(v) for v in w["values"])
            w64 = max(w64, max(_rel64(a, b, scale) for a, b in zip(g["values"], w["values"])))
    return sorted(set(problems)), w64, w32


def write() -> None:
    import simcase
    from simcase import Document
    doc = Document.from_dict(case())
    doc.validate()
    mesh, region_materials = simcase.transient_flow2d_mesh(doc)
    mfx.save_mesh(MESH, mesh, region_materials)
    text = json.dumps(fresh_record(), separators=(",", ":"), ensure_ascii=False) + "\n"
    RECORD.write_text(text, encoding="utf-8")
    print(RECORD.name, len(text.encode("utf-8")), MESH.stat().st_size)


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        write()
    else:
        raise SystemExit(__doc__)
