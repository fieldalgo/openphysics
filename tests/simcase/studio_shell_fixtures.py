# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Record fixtures of Studio's plates and shells (P7).

A fixture is the route's record (``shell_runs.record_of``) of a registered case solved through the public simcase API
(``simcase.run``): (p1), (p2'), (p3), (s1) and (s2). The meshes are the kind's structured grids, so no mesh is stored.
The roof's node coordinates come from sin and cos: they are compared bit for bit on Linux, where the fixtures were
written, and within 1e-12 of the mesh's extent on macOS and Windows, whose C libraries round them differently.

    python tests/simcase/studio_shell_fixtures.py --write     # once, under OPENBLAS_CORETYPE=SkylakeX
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
import studio_shell_cases as c  # noqa: E402

FIXTURES = HERE / "studio_session_fixtures"
NAMES = {"p1": "plate-mindlin", "p2'": "plate-angle-ply-16", "p3": "plate-three-ply", "s1": "shell-cross-ply",
         "s2": "shell-roof"}
#: the mesh a record was stored with, where the shipped example has a finer one since
STORED_MESH = {"p1": {"subdivision_count": [16, 16]}, "s1": {"subdivision_count": [16, 16]}}
F64_TOL, F32_TOL = 1e-9, 1e-6
NODE_TOL = 1e-12          # node coordinates on macOS and Windows; exact on Linux


def record_path(name) -> Path:
    return FIXTURES / f"shell-{NAMES[name]}-run-record.json"


def fresh_record(name) -> dict:
    from simcase import Document, run
    from simcase.studio import shell_runs
    doc = c.case(name)
    if name in STORED_MESH:
        doc["mesh"] = {**doc["mesh"], **STORED_MESH[name]}
    result = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    return json.loads(json.dumps(shell_runs.record_of(f"fixture-{NAMES[name]}", doc, result)))


def _decode(b64, dtype):
    return np.frombuffer(base64.b64decode(b64), dtype=dtype)


def _rel(a, b):
    scale = max(float(np.abs(b).max()) if b.size else 0.0, 1e-300)
    return float(np.abs(a - b).max() / scale) if b.size else 0.0


def compare(got, want):
    """``(problems, worst float64, worst float32)``: exact apart from solve results; a solve's float64 within 1e-9 of
    its scale and float32 within 1e-6 of its largest entry."""
    problems, w64, w32 = [], 0.0, 0.0
    for k in want:
        if k in ("nodal", "triangle", "frame", "values"):
            continue
        if k == "mesh" and sys.platform != "linux":
            nodes, stored = (_decode(m["nodes"], "<f8") for m in (got[k], want[k]))
            rest = [{name: v for name, v in m.items() if name != "nodes"} for m in (got[k], want[k])]
            if rest[0] != rest[1] or nodes.shape != stored.shape or _rel(nodes, stored) > NODE_TOL:
                problems.append(k)
        elif got.get(k) != want[k]:
            problems.append(k)
    for group in ("nodal", "triangle"):
        if got[group].keys() != want[group].keys():
            problems.append(group)
            continue
        for name, spec in want[group].items():
            g = got[group][name]
            if (g["unit"], g["components"]) != (spec["unit"], spec["components"]):
                problems.append(f"{group}.{name}")
            w32 = max(w32, _rel(_decode(g["values"], "<f4").astype(float), _decode(spec["values"], "<f4").astype(float)))
    if want["frame"] is not None:
        w32 = max(w32, _rel(_decode(got["frame"], "<f4").astype(float), _decode(want["frame"], "<f4").astype(float)))

    def walk(a, b, path):
        nonlocal w64
        if isinstance(b, dict):
            if not isinstance(a, dict) or a.keys() != b.keys():
                problems.append(path)
                return
            for k in b:
                walk(a[k], b[k], f"{path}.{k}")
        elif isinstance(b, list):
            if not isinstance(a, list) or len(a) != len(b):
                problems.append(path)
                return
            if b and all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in b):
                w64 = max(w64, _rel(np.asarray(a, float), np.asarray(b, float)))
            else:
                for i, (x, y) in enumerate(zip(a, b)):
                    walk(x, y, f"{path}[{i}]")
        elif isinstance(b, float) and isinstance(a, (int, float)):
            w64 = max(w64, abs(a - b) / max(abs(b), 1e-300))
        elif a != b:
            problems.append(path)

    for key in ("strain_energy", "maximum_displacement", "reaction_force_total", "laminate"):
        if key in want["values"] or key in got["values"]:
            walk(got["values"].get(key), want["values"].get(key), f"values.{key}")
    for key in set(want["values"]) - {"strain_energy", "maximum_displacement", "reaction_force_total", "laminate"}:
        if got["values"].get(key) != want["values"][key]:
            problems.append(f"values.{key}")
    return problems, w64, w32


def write() -> None:
    for name in NAMES:
        text = json.dumps(fresh_record(name), separators=(",", ":"), ensure_ascii=False) + "\n"
        record_path(name).write_text(text, encoding="utf-8")
        print(record_path(name).name, len(text.encode("utf-8")))


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        write()
    else:
        raise SystemExit(__doc__)
