# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Record fixtures of Studio's 2D physics page, the flow adapter (P7).

A fixture is the adapter's record (``physics2d_flow.record``) of a registered case solved on a stored mesh through the
public simcase API (``simcase.solve_flow2d`` on the region mesh ``simcase.flow2d_mesh`` gave): (c), (a) and (k). The
region meshes are stored as npz (as the transient magnetics fixtures are), so a mesher's result on another platform
does not change the comparison. ``result_sha256`` (engine bits) is not part of a fixture.

    python tests/simcase/studio_physics2d_fixtures.py --write     # once, under OPENBLAS_CORETYPE=SkylakeX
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
import studio_physics2d_cases as c  # noqa: E402

FIXTURES = HERE / "studio_session_fixtures"
NAMES = {"c": "channel-post", "a": "pipe-axisymmetric", "k": "couette"}
F64_TOL, F32_TOL = 1e-9, 1e-6
MAX_BYTES = 2_000_000


def mesh_path(name) -> Path:
    return FIXTURES / f"physics2d-{NAMES[name]}-mesh.npz"


def record_path(name) -> Path:
    return FIXTURES / f"physics2d-{NAMES[name]}-run-record.json"


def write_mesh(name) -> None:
    import simcase
    from simcase import Document
    doc = Document.from_dict(c.case(name))
    doc.validate()
    mesh, region_materials = simcase.flow2d_mesh(doc)
    mfx.save_mesh(mesh_path(name), mesh, region_materials)


def fresh_record(name) -> dict:
    import simcase
    from simcase import Document
    from simcase.studio import physics2d_flow
    doc = Document.from_dict(c.case(name))
    doc.validate()
    mesh, region_materials = mfx.load_mesh(mesh_path(name))
    result = simcase.solve_flow2d(doc, (mesh, region_materials))
    return json.loads(json.dumps(physics2d_flow.record(result)))


def _decode(b64, dtype):
    return np.frombuffer(base64.b64decode(b64), dtype=dtype)


def _rel(a, b, scale=None):
    if not b.size:
        return 0.0
    s = max(float(np.abs(b).max()) if scale is None else scale, 1e-300)
    return float(np.abs(a - b).max() / s)


def physical_scales(name, want) -> dict:
    """Post hoc (2026-12-22, after the registered comparison failed for (k)): a field that is exactly zero in the
    closed form (Couette's u_y and p) holds round-off only, which differs between kernels by its own size. These
    scales compare it against the flow's: the largest speed for a velocity component, μ U / L (the Stokes pressure
    scale: μ the background's viscosity, U the largest prescribed speed, L the domain's smallest extent) for the
    pressure and its range. Never used for the registered verdict."""
    from simcase import Document
    si = Document.from_dict(c.case(name)).si
    component = next(iter(si["geometry"]["components"].values()))
    mu = float(si["materials"][component["background"]["material"]]["dynamic_viscosity"])
    entry = next(iter(si["physics"].values()))
    speed = max(float(np.hypot(*map(float, v))) for v in entry["prescribed_velocity"].values())
    d = component["domain"]
    stress = mu * speed / min(float(d["xmax"]) - float(d["xmin"]), float(d["ymax"]) - float(d["ymin"]))
    largest = float(np.abs(_decode(next(f for f in want["fields"] if f["name"] == "speed")["values"], "<f4")).max())
    return {f["name"]: (stress if f["name"] == "pressure" else largest) for f in want["fields"]} | {"Pa": stress}


def compare(got, want, scales=None):
    """``(problems, worst float64, worst float32)``. Exact: the mesh, the field and column descriptions, the labels and
    units. Solve results (as registered, ``scales`` None): float32 maps within 1e-6 of their largest entry; float64
    numbers within 1e-9 of their scale (a boundary column's largest entry, the balance's largest inflow, a value's own
    size, a field's scale its own size, the force balance's sum the largest force). ``scales`` (post hoc, ``physical_scales``) gives a field's or a pressure value's scale a lower bound."""
    scales = scales or {}
    problems, w64, w32 = [], 0.0, 0.0
    if got["mesh"] != want["mesh"]:
        problems.append("mesh")
    if [{k: v for k, v in f.items() if k not in ("values", "scale")} for f in got["fields"]] != \
            [{k: v for k, v in f.items() if k not in ("values", "scale")} for f in want["fields"]]:
        problems.append("fields")
    else:
        for g, w in zip(got["fields"], want["fields"]):
            w64 = max(w64, abs(g["scale"] - w["scale"]) / max(abs(w["scale"]), 1e-300))
            b = _decode(w["values"], "<f4").astype(float)
            scale = max(float(np.abs(b).max()), scales[w["name"]]) if w["name"] in scales else None
            w32 = max(w32, _rel(_decode(g["values"], "<f4").astype(float), b, scale))
    if {k: v for k, v in got["vector"].items() if k != "values"} != {k: v for k, v in want["vector"].items() if k != "values"}:
        problems.append("vector")
    else:
        w32 = max(w32, _rel(_decode(got["vector"]["values"], "<f4").astype(float),
                            _decode(want["vector"]["values"], "<f4").astype(float)))
    for key in ("default_field", "history"):
        if got.get(key) != want.get(key):
            problems.append(key)
    gb, wb = got["boundary"], want["boundary"]
    if gb["columns"] != wb["columns"] or [r["name"] for r in gb["rows"]] != [r["name"] for r in wb["rows"]]:
        problems.append("boundary")
    else:
        for col in wb["columns"]:
            k = col["key"]
            a = np.array([r[k] for r in gb["rows"]], float)
            b = np.array([r[k] for r in wb["rows"]], float)
            w64 = max(w64, _rel(a, b))
        if (gb["equilibrium"] is None) != (wb["equilibrium"] is None) or \
                gb["note"].split(":")[0] != wb["note"].split(":")[0]:
            problems.append("boundary.equilibrium")
        elif wb["equilibrium"] is not None:
            largest = max(abs(r[col["key"]]) for r in wb["rows"] for col in wb["columns"] if col["key"].startswith("force"))
            w64 = max(w64, float(np.abs(np.subtract(gb["equilibrium"]["sum"], wb["equilibrium"]["sum"])).max()) / largest)
        if (gb["depth"] is None) != (wb["depth"] is None):
            problems.append("boundary.depth")
        elif wb["depth"] is not None:
            w64 = max(w64, abs(gb["depth"] - wb["depth"]) / wb["depth"])
    ga, wa = got["balance"], want["balance"]
    if ga["unit"] != wa["unit"]:
        problems.append("balance.unit")
    inflow = max(abs(wa["largest_inflow"]), 1e-300)
    w64 = max(w64, abs(ga["largest_inflow"] - wa["largest_inflow"]) / inflow, abs(ga["sum"] - wa["sum"]) / inflow)
    if len(got["values"]) != len(want["values"]):
        problems.append("values")
    else:
        for g, w in zip(got["values"], want["values"]):
            if g[0] != w[0] or g[2] != w[2]:
                problems.append(f"values.{w[0]}")
            elif isinstance(w[1], float):
                scale = max(abs(w[1]), scales.get(w[2], 0.0) if w[2] == "Pa" else 0.0, 1e-300)
                w64 = max(w64, abs(g[1] - w[1]) / scale)
            elif g[1] != w[1]:
                problems.append(f"values.{w[0]}")
    return problems, w64, w32


def write() -> None:
    for name in NAMES:
        write_mesh(name)
        text = json.dumps(fresh_record(name), separators=(",", ":"), ensure_ascii=False) + "\n"
        record_path(name).write_text(text, encoding="utf-8")
        print(record_path(name).name, len(text.encode("utf-8")), mesh_path(name).stat().st_size)


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        write()
    else:
        raise SystemExit(__doc__)
