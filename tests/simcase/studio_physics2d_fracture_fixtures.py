# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The record fixture of Studio's phase-field fracture page (P7): the fracture adapter's record
(``physics2d_fracture.record``) of the shipped edge-cracked plate at load factors 0.4 and 0.8, where the crack stays
put (a step where it runs is sensitive to rounding, so it is not a fixture), solved through the public simcase API
(``simcase.solve_phase_field_fracture2d``) on a stored region mesh, so a mesher's result on another platform does not
change the comparison. ``result_sha256`` (engine bits) is not part of the fixture.

    python tests/simcase/studio_physics2d_fracture_fixtures.py --write     # once, under OPENBLAS_CORETYPE=SkylakeX
"""
from __future__ import annotations

import base64
import copy
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import studio_magnetics2d_fixtures as mfx  # noqa: E402  (save_mesh, load_mesh)

FIXTURES = HERE / "studio_session_fixtures"
MESH = FIXTURES / "physics2d-fracture-plate-mesh.npz"
RECORD = FIXTURES / "physics2d-fracture-plate-run-record.json"
F64_TOL, F32_TOL = 1e-9, 1e-6
MAX_BYTES = 2_000_000
FACTORS = [0.4, 0.8]
#: the value rows that are counts: compared and reported, not part of the verdict (the registration's P7 numbers
#: are the floats; the counts are reported per kernel)
COUNTS = ("Staggered iterations",)


def case() -> dict:
    import simcase
    doc = copy.deepcopy(simcase.examples.EXAMPLES["phase_field_edge_crack"])
    doc["physics"]["crack"]["load_factors"] = {"values": list(FACTORS)}
    return doc


def fresh_record() -> dict:
    import simcase
    from simcase import Document
    from simcase.studio import physics2d_fracture
    doc = Document.from_dict(case())
    doc.validate()
    mesh, region_materials = mfx.load_mesh(MESH)
    result = simcase.solve_phase_field_fracture2d(doc, (mesh, region_materials))
    return json.loads(json.dumps(physics2d_fracture.record(result)))


def _f32(b64):
    return np.frombuffer(base64.b64decode(b64), dtype="<f4").astype(float)


def _rel32(a, b):
    a, b = _f32(a), _f32(b)
    return float(np.abs(a - b).max() / max(float(np.abs(b).max()), 1e-300)) if b.size else 0.0


def _rel64(a, b, scale):
    return abs(float(a) - float(b)) / max(scale, 1e-300)


#: the boundary columns that are reactions (a force per depth, x and y)
REACTIONS = ("reaction_x", "reaction_y")


def compare(got, want, reaction_scale=False):
    """``(problems, worst float64, worst float32, counts)``. Exact: the mesh, the path, the field and vector
    descriptions, the columns and notes, the warnings, the labels and units. Float32 maps (every kept step) within
    1e-6 of their largest entry; float64 numbers within 1e-9 of their scale (a boundary column's or the curve's largest
    entry over the run, a value's own size), as registered. ``counts``: [(label, step, got, want)] of the counts that
    differ (the staggered iterations), reported and not part of the verdict.

    ``reaction_scale`` (post hoc, 2026-12-23, after the registered comparison failed under four of five kernels): the
    reaction columns are measured against the largest reaction of the run in either component, instead of their own
    column's largest entry. The x reactions are zero in theory (about 1e-11 N/m against 3.5e5 N/m in y): their own
    size is round-off, which differs between kernels by its own size. Never used for the registered verdict."""
    problems, w64, w32, counts = [], 0.0, 0.0, []
    for key in ("mesh", "path", "default_field", "complete", "warnings"):
        if got.get(key) != want.get(key):
            problems.append(key)
    strip = lambda fs: [{k: v for k, v in f.items() if k not in ("values", "scale")} for f in fs]  # noqa: E731
    if strip(got["fields"]) != strip(want["fields"]):
        problems.append("fields")
    if {k: v for k, v in got["vector"].items() if k != "values"} != {k: v for k, v in want["vector"].items() if k != "values"}:
        problems.append("vector")
    if problems:
        return problems, w64, w32, counts
    for g, w in zip(got["fields"], want["fields"]):
        w64 = max(w64, _rel64(g["scale"], w["scale"], abs(w["scale"])))
        w32 = max(w32, _rel32(g["values"], w["values"]))
    gs, ws = got["steps"], want["steps"]
    for name, maps in ws["fields"].items():
        for a, b in zip(gs["fields"][name], maps):
            w32 = max(w32, _rel32(a, b))
    for a, b in zip(gs["vector"], ws["vector"]):
        w32 = max(w32, _rel32(a, b))
    if got["boundary"]["columns"] != want["boundary"]["columns"] or got["boundary"]["note"] != want["boundary"]["note"]:
        problems.append("boundary")
    for col in [c["key"] for c in want["boundary"]["columns"]]:
        of = REACTIONS if reaction_scale and col in REACTIONS else (col,)
        every = [r[c] for rows in ws["boundary_rows"] for r in rows for c in of if r[c] is not None]
        scale = max((abs(v) for v in every), default=0.0)
        for grows, wrows in zip(gs["boundary_rows"], ws["boundary_rows"]):
            for g, w in zip(grows, wrows):
                if g["name"] != w["name"] or (g[col] is None) != (w[col] is None):
                    problems.append(f"boundary.{col}")
                elif w[col] is not None:
                    w64 = max(w64, _rel64(g[col], w[col], scale))
    for k, (gvals, wvals) in enumerate(zip(gs["values"], ws["values"])):
        for g, w in zip(gvals, wvals):
            if g[0] != w[0] or g[2] != w[2]:
                problems.append(f"values.{w[0]}")
            elif w[0] in COUNTS:
                if g[1] != w[1]:
                    counts.append((w[0], k, g[1], w[1]))
            elif isinstance(w[1], float):
                w64 = max(w64, _rel64(g[1], w[1], abs(w[1])))
            elif g[1] != w[1]:
                problems.append(f"values.{w[0]}")
    gh, wh = got["history"], want["history"]
    if (gh["title"], gh["unit"], gh["x"]["unit"], gh["x"]["title"]) != (wh["title"], wh["unit"], wh["x"]["unit"], wh["x"]["title"]) or \
            [s["name"] for s in gh["series"]] != [s["name"] for s in wh["series"]]:
        problems.append("history")
    else:
        for key in ("values", "at"):
            scale = max(abs(v) for v in wh["x"][key])
            w64 = max(w64, max(_rel64(a, b, scale) for a, b in zip(gh["x"][key], wh["x"][key])))
        for g, w in zip(gh["series"], wh["series"]):
            scale = max(abs(v) for v in w["values"])
            w64 = max(w64, max(_rel64(a, b, scale) for a, b in zip(g["values"], w["values"])))
    return sorted(set(problems)), w64, w32, counts


def write() -> None:
    import simcase
    from simcase import Document
    doc = Document.from_dict(case())
    doc.validate()
    mesh, region_materials = simcase.phase_field_fracture2d_mesh(doc)
    mfx.save_mesh(MESH, mesh, region_materials)
    text = json.dumps(fresh_record(), separators=(",", ":"), ensure_ascii=False) + "\n"
    RECORD.write_text(text, encoding="utf-8")
    print(RECORD.name, len(text.encode("utf-8")), MESH.stat().st_size)


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        write()
    else:
        raise SystemExit(__doc__)
