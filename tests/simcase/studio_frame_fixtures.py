# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Record fixtures of Studio's 3D frames (F7).

A fixture is the route's record (``frame_runs.record_of`` of ``frame_runs.record_body``) of a registered case solved
through the public simcase API (``simcase.run``): the portal, the beam modes, the column buckling, the portal with
point loads and the portal on springs. ``compare`` holds a fresh record to a stored one:
- the document, names, counts, units and the structure exactly; the run id, the seconds and the SHA-256 of the
  result arrays (bits that differ with the BLAS kernel) are not compared;
- float64 arrays and summary numbers within 1e-9 of their scale; float32 shapes within 1e-6 of their largest entry;
  integer arrays exactly;
- post hoc (after the first comparison under Haswell):
  - the equilibrium residuals are compared absolutely, within 1e-9. They are already normalised: the summary divides
    the force (moment) imbalance by the sum of the absolute applied, reaction and spring forces (moments) of the
    document, so 1e-9 is 1e-9 of its loads whatever the unit of force. Measured under Haswell against the SkylakeX
    fixtures: the registered relative comparison of each value failed at 2.8e-4 (points, force: 2.355e-13 against
    2.354e-13) and 2.1e-3 (springs, moment); the normalised differences are 6.6e-17 and 1.4e-16 of the loads;
  - the torsion energy fractions are compared absolutely, within 1e-9 (a fraction of the mode's energy: 4e-59
    against 1e-37 when a mode does not twist);
  - the shapes of repeated modes (equal factors within 1e-9, as a square section gives) are compared as the subspace
    they span, since either kernel may return any basis of it: each fresh shape lies in the stored span within 1e-6.

    python tests/simcase/studio_frame_fixtures.py --write     # once, under OPENBLAS_CORETYPE=SkylakeX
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
import studio_frame_cases as c  # noqa: E402

FIXTURES = HERE / "studio_session_fixtures"
F64_TOL, F32_TOL = 1e-9, 1e-6
SKIP = ("run", "seconds", "result_sha256")
#: compared absolutely, against their natural scale 1 (post hoc; see the module docstring)
ABSOLUTE = ("equilibrium_residual", "torsion_energy_fraction")
#: base64 arrays by key: dtype
DTYPES = {"nodes": "<f8", "axes": "<f8", "member_ends": "<i4", "connectivity": "<i4", "member_of_element": "<i4",
          "element_part": "<i4", "normal_stress_points": "<i4"}


def record_path(name) -> Path:
    return FIXTURES / f"frame-{name.replace('_', '-')}-run-record.json"


def fresh_record(name) -> dict:
    from simcase import Document, run
    from simcase.studio import frame_runs
    doc = c.case(name)
    result = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    return json.loads(json.dumps(frame_runs.record_of(f"fixture-{name}", doc, frame_runs.record_body(result))))


def _decode(text, dtype):
    return np.frombuffer(base64.b64decode(text), dtype=dtype)


def _rel(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if not b.size:
        return 0.0 if not a.size else float("inf")
    scale = max(float(np.abs(b).max()), 1e-300)
    return float(np.abs(a - b).max() / scale)


def _dtype(path, key):
    if key in DTYPES:
        return DTYPES[key]
    if path.startswith("modes") and key.endswith(("displacement", "rotation")):
        return "<f4"
    return "<f8"


def _span(x, y, factors):
    """The largest distance of a fresh shape from the span of the stored shapes of its cluster of equal factors,
    over the stored shapes' largest entry."""
    count = len(factors)
    x, y = x.astype(float).reshape(count, -1), y.astype(float).reshape(count, -1)
    worst, start = 0.0, 0
    while start < count:
        end = start + 1
        while end < count and abs(factors[end] - factors[start]) <= 1e-9 * abs(factors[start]):
            end += 1
        q, _ = np.linalg.qr(y[start:end].T)
        for v in x[start:end]:
            worst = max(worst, float(np.abs(v - q @ (q.T @ v)).max()))
        start = end
    return worst / max(float(np.abs(y).max()), 1e-300)


def compare(got, want):
    """``(problems, worst float64, worst float32)``."""
    problems, worst = [], {"f8": 0.0, "f4": 0.0}
    factors = _decode(want["modes"]["factor"], "<f8") if "modes" in want else None

    def array(a, b, path, key):
        dtype = _dtype(path, key)
        x, y = _decode(a, dtype), _decode(b, dtype)
        if x.shape != y.shape:
            problems.append(path)
        elif dtype.endswith("i4"):
            if not np.array_equal(x, y):
                problems.append(path)
        elif any(k in path for k in ABSOLUTE):
            r = float(np.abs(x - y).max()) if y.size else 0.0
            worst["f8"] = max(worst["f8"], r)
            if r > F64_TOL:
                problems.append(f"{path} ({r:.2e})")
        elif dtype.endswith("f4") and path.startswith("modes"):
            r = _span(x, y, factors)
            worst["f4"] = max(worst["f4"], r)
            if r > F32_TOL:
                problems.append(f"{path} ({r:.2e})")
        else:
            tol, slot = (F32_TOL, "f4") if dtype.endswith("f4") else (F64_TOL, "f8")
            r = _rel(x, y)
            worst[slot] = max(worst[slot], r)
            if r > tol:
                problems.append(f"{path} ({r:.2e})")

    def walk(a, b, path, key=""):
        if isinstance(b, dict):
            if not isinstance(a, dict) or a.keys() != b.keys():
                problems.append(path)
                return
            for k in b:
                if not path and k in SKIP:
                    continue
                walk(a[k], b[k], f"{path}.{k}" if path else k, k)
        elif isinstance(b, list):
            if not isinstance(a, list) or len(a) != len(b):
                problems.append(path)
                return
            for i, (x, y) in enumerate(zip(a, b)):
                walk(x, y, f"{path}[{i}]", key)
        elif isinstance(b, str) and (key in DTYPES or key in ("values", "factor") or path.startswith(("stations",
                                                                                                    "nodal", "modes",
                                                                                                    "prestress"))):
            if path.startswith("document") or key in ("unit", "factor_name"):
                if a != b:
                    problems.append(path)
            else:
                array(a, b, path, key)
        elif isinstance(b, float) and isinstance(a, (int, float)) and not isinstance(a, bool):
            r = abs(a - b) if any(k in path for k in ABSOLUTE) else abs(a - b) / max(abs(b), 1e-300) if b else abs(a)
            worst["f8"] = max(worst["f8"], r)
            if r > F64_TOL:
                problems.append(f"{path} ({r:.2e})")
        elif a != b:
            problems.append(path)

    walk(got, want, "")
    return problems, worst["f8"], worst["f4"]


def write() -> None:
    for name in c.FIXTURES:
        text = json.dumps(fresh_record(name), separators=(",", ":"), ensure_ascii=False) + "\n"
        record_path(name).write_text(text, encoding="utf-8")
        print(record_path(name).name, len(text.encode("utf-8")))


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        write()
    else:
        raise SystemExit(__doc__)
