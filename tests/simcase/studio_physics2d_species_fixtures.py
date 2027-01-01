# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The record fixtures of Studio's species transport on the 2D physics page (P7): the species adapter's record
(``physics2d_species.record``) of the shipped tubular reactor (steady) and of the page's filling tube over its first
two study intervals (three instants, adaptive steps), each solved through the public simcase API
(``simcase.solve_species_transport2d``) on a stored region mesh, so a mesher's result on another platform does not
change the comparison. ``result_sha256`` (engine bits) is not part of a fixture.

    python tests/simcase/studio_physics2d_species_fixtures.py --write     # once, under OPENBLAS_CORETYPE=SkylakeX

The comparison (registered 2026-12-23): float32 maps within 1e-6 of their largest entry; float64 numbers within 1e-9
of their scale. A boundary column's scale is its largest entry over the rows, a history series' its largest value, a
value's its own size, except two values whose own size is round-off by nature, set here before any kernel was run: a
species' balance closure (about 1e-20 mol/(m s)) is measured against that species' largest balance term, and the
relative residual (about 1e-16) against its normalization, 1. The adaptive step counts are reported, not compared.
"""
from __future__ import annotations

import base64
import copy
import json
import sys
from pathlib import Path

import numpy as np

import simcase

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import studio_magnetics2d_fixtures as mfx  # noqa: E402  (save_mesh, load_mesh)

FIXTURES = HERE / "studio_session_fixtures"
STATIC = Path(simcase.__file__).parent / "studio" / "static"     # the imported package's, also in the installed run
F64_TOL, F32_TOL = 1e-9, 1e-6
MAX_BYTES = 2_000_000
CASES = ("tube", "filling")
#: the value rows that are counts of the adaptive steps: reported, never compared
STEP_COUNTS = ("Steps accepted (the run's)", "Steps rejected (the run's)")


def case(name) -> dict:
    if name == "tube":
        return json.loads((HERE.parents[1] / "examples" / "simcase" / "species_tubular_reactor.json").read_text("utf-8"))
    shipped = json.loads((STATIC / "physics2d-species-examples.json").read_text("utf-8"))
    doc = copy.deepcopy(next(x for x in shipped if x["name"] == "species_tube_filling")["document"])
    doc["study"]["time"]["values"] = [0, 10, 20]
    return doc


def mesh_path(name) -> Path:
    return FIXTURES / f"physics2d-species-{name}-mesh.npz"


def record_path(name) -> Path:
    return FIXTURES / f"physics2d-species-{name}-run-record.json"


def fresh(name):
    """``(record, result)`` of the case on its stored mesh."""
    import simcase
    from simcase import Document
    from simcase.studio import physics2d_species
    doc = Document.from_dict(case(name))
    doc.validate()
    mesh, region_materials = mfx.load_mesh(mesh_path(name))
    result = simcase.solve_species_transport2d(doc, (mesh, region_materials))
    return json.loads(json.dumps(physics2d_species.record(result))), result


def _f32(b64):
    return np.frombuffer(base64.b64decode(b64), dtype="<f4").astype(float)


def _rel32(a, b):
    a, b = _f32(a), _f32(b)
    return float(np.abs(a - b).max() / max(float(np.abs(b).max()), 1e-300)) if b.size else 0.0


def _rel64(a, b, scale):
    return abs(float(a) - float(b)) / max(scale, 1e-300)


def _value_scale(label, value, rows, record):
    if label.startswith("Balance closure "):
        nm = label[len("Balance closure "):]
        terms = [abs(v) for r in record["boundary"]["rows"] if r["species"] == nm
                 for v in (r["diffusive_inflow"], r["advective_inflow"]) if v is not None]
        terms += [abs(v) for lab, v, _u in rows if lab == f"Production {nm}"]
        return max(terms)
    if label == "Relative residual (scaled)":
        return 1.0
    return abs(value)


def steps_of(record):
    """{label: value} of the adaptive step counts (reported, not compared)."""
    return {row[0]: row[1] for row in record["values"] if row[0] in STEP_COUNTS}


def compare(got, want):
    """``(problems, worst float64, worst float32)``. Exact: the mesh, the times, the field descriptions, the row names,
    the labels and units, the counts of nodes below 0. The adaptive step counts are left out (``steps_of``)."""
    problems, w64, w32 = [], 0.0, 0.0
    for key in ("mesh", "default_field"):
        if got[key] != want[key]:
            problems.append(key)
    if got.get("time") != want.get("time"):
        problems.append("time")
    strip = lambda fs: [{k: v for k, v in f.items() if k not in ("values", "scale")} for f in fs]  # noqa: E731
    if strip(got["fields"]) != strip(want["fields"]):
        problems.append("fields")
    if (got["vector"] is None) != (want["vector"] is None):
        problems.append("vector")
    if problems:
        return problems, w64, w32
    for g, w in zip(got["fields"], want["fields"]):
        w64 = max(w64, _rel64(g["scale"], w["scale"], abs(w["scale"])))
        w32 = max(w32, _rel32(g["values"], w["values"]))
    for name, maps in (want.get("steps") or {}).get("fields", {}).items():
        for a, b in zip(got["steps"]["fields"][name], maps):
            w32 = max(w32, _rel32(a, b))
    if want["vector"] is not None:
        w32 = max(w32, _rel32(got["vector"]["values"], want["vector"]["values"]))
    gb, wb = got["boundary"], want["boundary"]
    if gb["columns"] != wb["columns"] or gb["note"] != wb["note"] or [r["name"] for r in gb["rows"]] != [r["name"] for r in wb["rows"]]:
        problems.append("boundary")
    else:
        for col in (c["key"] for c in wb["columns"]):
            scale = max((abs(r[col]) for r in wb["rows"] if r[col] is not None), default=0.0)
            for g, w in zip(gb["rows"], wb["rows"]):
                if (g[col] is None) != (w[col] is None):
                    problems.append(f"boundary.{col}")
                elif w[col] is not None:
                    w64 = max(w64, _rel64(g[col], w[col], scale))
    for gvals, wvals in zip((got.get("steps") or {}).get("values", [got["values"]]),
                            (want.get("steps") or {}).get("values", [want["values"]])):
        for g, w in zip(gvals, wvals):
            if g[0] != w[0] or g[2] != w[2]:
                problems.append(f"values.{w[0]}")
            elif w[0] in STEP_COUNTS:
                continue
            elif isinstance(w[1], float):
                w64 = max(w64, _rel64(g[1], w[1], _value_scale(w[0], w[1], wvals, want)))
            elif g[1] != w[1]:
                problems.append(f"values.{w[0]}")
    gh, wh = got["history"], want["history"]
    if (gh is None) != (wh is None):
        problems.append("history")
    elif wh is not None:
        if {k: v for k, v in gh.items() if k != "series"} != {k: v for k, v in wh.items() if k != "series"} or \
                [s["name"] for s in gh["series"]] != [s["name"] for s in wh["series"]]:
            problems.append("history")
        else:
            for g, w in zip(gh["series"], wh["series"]):
                scale = max(abs(v) for v in w["values"])
                w64 = max(w64, max(_rel64(a, b, scale) for a, b in zip(g["values"], w["values"])))
    return sorted(set(problems)), w64, w32


def write() -> None:
    import simcase
    from simcase import Document
    for name in CASES:
        doc = Document.from_dict(case(name))
        doc.validate()
        mesh, region_materials = simcase.species_transport2d_mesh(doc)
        mfx.save_mesh(mesh_path(name), mesh, region_materials)
        record, _result = fresh(name)
        text = json.dumps(record, separators=(",", ":"), ensure_ascii=False) + "\n"
        record_path(name).write_text(text, encoding="utf-8")
        print(record_path(name).name, len(text.encode("utf-8")), mesh_path(name).stat().st_size, steps_of(record))


def report() -> None:
    """Under the current kernel: each case's worst differences and step counts against its fixture (not a test)."""
    for name in CASES:
        want = json.loads(record_path(name).read_text(encoding="utf-8"))
        got, _result = fresh(name)
        problems, w64, w32 = compare(got, want)
        print(json.dumps({"case": name, "problems": problems, "float64": w64, "float32": w32,
                          "steps": steps_of(got), "fixture_steps": steps_of(want)}))


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        write()
    elif sys.argv[1:] == ["--report"]:
        report()
    else:
        raise SystemExit(__doc__)
