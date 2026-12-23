# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The record fixture of Studio's phase-change page (P7): the phase-change adapter's record
(``physics2d_phase_change.record``) of the page's heated wax square at 20 x 20 cells over 40 steps of 18 s, solved
through the public simcase API (``simcase.solve_phase_change2d``) on a stored mesh, so a mesher's result elsewhere
does not change the comparison. ``result_sha256`` (engine bits) is not part of the fixture.

    python tests/simcase/studio_physics2d_phase_change_fixtures.py --write     # once, under OPENBLAS_CORETYPE=SkylakeX

The comparison (registered): exact for the mesh, the times, the labels, units and texts and the Newton iteration
counts; the float32 maps within 1e-6 of their largest entry at every kept instant; every float64 number within 1e-9
of its scale. A number's scale: for a side column and the history, its largest magnitude over the run; for a value
row, its largest magnitude over the run, except two rows whose size is round-off: the step's heat-rate imbalance (its
scale is the largest side rate of the run, the rates it balances) and the largest relative step imbalance (a ratio of
rates: scale 1).
"""
from __future__ import annotations

import base64
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

FIXTURES = HERE / "studio_session_fixtures"
MESH = FIXTURES / "physics2d-phase-change-square-mesh.npz"
RECORD = FIXTURES / "physics2d-phase-change-square-run-record.json"
EXAMPLES = HERE.parents[1] / "packages" / "simcase" / "src" / "simcase" / "studio" / "static" / \
    "physics2d-phase-change-examples.json"
F64_TOL, F32_TOL = 1e-9, 1e-6
MAX_BYTES = 2_000_000
STEPS, DT = 40, 18.0
IMBALANCE = "Heat-rate imbalance of the step to this instant, per depth"
RELATIVE = "Largest relative step imbalance (run)"
ITERATIONS = "Newton iterations of the step to this instant"


def case() -> dict:
    shipped = json.loads(EXAMPLES.read_text(encoding="utf-8"))
    doc = next(x for x in shipped if x["name"] == "phase_change_heated_square")["document"]
    doc["study"]["time"]["values"] = [round(DT * i, 10) for i in range(STEPS + 1)]
    return doc


def save_mesh(path, mesh) -> None:
    """The rectangle grid: nodes, triangles and each side's nodes and edges (it has no regions)."""
    arrays = {"nodes": np.asarray(mesh.nodes, float), "triangles": np.asarray(mesh.triangles, np.int64),
              "sides": np.array(json.dumps(list(mesh.boundary)))}
    for i, side in enumerate(mesh.boundary):
        arrays[f"boundary__{i}"] = np.asarray(mesh.boundary[side], np.int64)
        arrays[f"boundary_edges__{i}"] = np.asarray(mesh.boundary_edges[side], np.int64)
    np.savez_compressed(path, **arrays)


def load_mesh(path):
    from galerkin.mesh import Mesh
    z = np.load(path)
    sides = json.loads(str(z["sides"]))
    return Mesh(z["nodes"], z["triangles"], {s: z[f"boundary__{i}"] for i, s in enumerate(sides)},
                {s: z[f"boundary_edges__{i}"] for i, s in enumerate(sides)})


def fresh_record() -> dict:
    import simcase
    from simcase import Document
    from simcase.studio import physics2d_phase_change
    doc = Document.from_dict(case())
    doc.validate()
    mesh = load_mesh(MESH)
    result = simcase.solve_phase_change2d(doc, (mesh, None))
    return json.loads(json.dumps(physics2d_phase_change.record(result)))


def _f32(b64):
    return np.frombuffer(base64.b64decode(b64), dtype="<f4").astype(float)


def _rel32(a, b):
    a, b = _f32(a), _f32(b)
    return float(np.abs(a - b).max() / max(float(np.abs(b).max()), 1e-300)) if b.size else 0.0


def _rel64(a, b, scale):
    return abs(float(a) - float(b)) / max(scale, 1e-300)


def compare(got, want):
    """``(problems, worst float64, worst float32)`` as the module's docstring registers it."""
    problems, w64, w32 = [], 0.0, 0.0
    for key in ("mesh", "time", "default_field", "isolines", "warnings", "balance"):
        if got[key] != want[key]:
            problems.append(key)
    strip = lambda fs: [{k: v for k, v in f.items() if k not in ("values", "scale")} for f in fs]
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
    if got["boundary"]["columns"] != want["boundary"]["columns"] or got["boundary"]["note"] != want["boundary"]["note"]:
        problems.append("boundary")
    columns = [c["key"] for c in want["boundary"]["columns"]]
    rates = 0.0
    for col in columns:
        every = [r[col] for rows in ws["boundary_rows"] for r in rows if r[col] is not None]
        scale = max((abs(v) for v in every), default=0.0)
        rates = max(rates, scale)
        for grows, wrows in zip(gs["boundary_rows"], ws["boundary_rows"]):
            for g, w in zip(grows, wrows):
                if g["name"] != w["name"] or (g[col] is None) != (w[col] is None):
                    problems.append(f"boundary.{col}")
                elif w[col] is not None:
                    w64 = max(w64, _rel64(g[col], w[col], scale))
    labels = [row[0] for row in ws["values"][0]]
    scales = {}
    for i, label in enumerate(labels):
        numbers = [abs(v[i][1]) for v in ws["values"] if isinstance(v[i][1], float)]
        scales[label] = rates if label == IMBALANCE else 1.0 if label == RELATIVE else max(numbers, default=0.0)
    for gvals, wvals in zip(gs["values"], ws["values"]):
        for g, w in zip(gvals, wvals):
            if g[0] != w[0] or g[2] != w[2]:
                problems.append(f"values.{w[0]}")
            elif isinstance(w[1], float):
                w64 = max(w64, _rel64(g[1], w[1], scales[w[0]]))
            elif g[1] != w[1]:                       # texts, None and the iteration counts: exact
                problems.append(f"values.{w[0]}")
    gh, wh = got["history"], want["history"]
    if {k: v for k, v in gh.items() if k != "series"} != {k: v for k, v in wh.items() if k != "series"}:
        problems.append("history")
    for g, w in zip(gh["series"], wh["series"]):
        scale = max(abs(v) for v in w["values"])
        w64 = max(w64, max(_rel64(a, b, scale) for a, b in zip(g["values"], w["values"])))
    return sorted(set(problems)), w64, w32


def write() -> None:
    import simcase
    from simcase import Document
    doc = Document.from_dict(case())
    doc.validate()
    mesh, _none = simcase.phase_change2d_mesh(doc)
    save_mesh(MESH, mesh)
    text = json.dumps(fresh_record(), separators=(",", ":"), ensure_ascii=False) + "\n"
    RECORD.write_text(text, encoding="utf-8")
    print(RECORD.name, len(text.encode("utf-8")), MESH.stat().st_size)


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        write()
    else:
        raise SystemExit(__doc__)
