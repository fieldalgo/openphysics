# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""S6: Studio's transient magnetics records against fixtures on stored meshes (amendments A3, A4).

Pre-registered (fixed before implementation, 2026-12-21; never loosened): four record fixtures ((e1), (e2), (m1'),
(m3')), order-independent; exact apart from solve results; float64 within 1e-9 of its scale; float32 within 1e-6 of
its largest entry; each passes under SkylakeX, Haswell, Sandybridge, Nehalem and Prescott with one thread. A4: a
fixture holds the field maps of its last kept instant; ``kept_all`` (the kept-instant list) is compared exactly.
"""
from __future__ import annotations

import base64
import json
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import studio_magnetics2d_fixtures as fx  # noqa: E402

#: arrays the solve computes (compared within the rules); every other entry is exact
SOLVED_SERIES = None          # every series is a solve result
F64_TOL, F32_TOL = 1e-9, 1e-6


def _decode(b64, dtype):
    return np.frombuffer(base64.b64decode(b64), dtype=dtype)


def _close(a, b, tol):
    scale = max(float(np.abs(b).max()) if b.size else 0.0, 1e-300)
    return float(np.abs(a - b).max() / scale) if b.size else 0.0


def compare(got, want):
    """``(problems, worst float64, worst float32)`` of two records."""
    problems, w64, w32 = [], 0.0, 0.0
    exact = {k: v for k, v in want.items() if k not in ("series", "frames", "values")}
    for k, v in exact.items():
        if got.get(k) != v:
            problems.append(k)
    for name, s in want["series"].items():
        g = got["series"][name]
        if (g["unit"], g["labels"], g["shape"]) != (s["unit"], s["labels"], s["shape"]):
            problems.append(f"series.{name}")
            continue
        w64 = max(w64, _close(_decode(g["values"], "<f8"), _decode(s["values"], "<f8"), F64_TOL))
    for name, frames in want["frames"].items():
        for g, s in zip(got["frames"][name], frames):
            w32 = max(w32, _close(_decode(g, "<f4"), _decode(s, "<f4"), F32_TOL))
    vals = json.loads(json.dumps(want["values"]))
    gvals = json.loads(json.dumps(got["values"]))

    def walk(a, b, path):
        nonlocal w64
        if isinstance(b, dict) and "value" in b and isinstance(b["value"], (int, float)):
            if a.get("unit") != b.get("unit"):
                problems.append(path)
            scale = max(abs(b["value"]), 1e-300)
            w64 = max(w64, abs(a["value"] - b["value"]) / scale if path.endswith(("_at_end", "torque")) else
                      abs(a["value"] - b["value"]) / scale)
        elif isinstance(b, dict):
            if set(a) != set(b):
                problems.append(path)
            for k in b:
                walk(a.get(k, {}), b[k], f"{path}.{k}")
        elif a != b:
            problems.append(path)
    walk(gvals, vals, "values")
    return problems, w64, w32


@pytest.fixture
def isolated():
    from simcase.studio import magnetics2d_runs as m
    m.runs.runs.clear()
    yield
    m.runs.runs.clear()


@pytest.mark.parametrize("name", list(fx.CASES))
def test_s6_the_fixture_is_the_route_s_record(isolated, name):
    want = json.loads(fx.record_path(name).read_text(encoding="utf-8"))
    got = fx.fresh_record(name)
    problems, w64, w32 = compare(got, want)
    print(f"S6 {fx.record_path(name).name}: exact apart from solve results {not problems}; largest solve difference "
          f"{w64:.3g} (float64, of its scale), {w32:.3g} (float32, of the largest entry)")
    assert not problems, problems
    assert w64 <= F64_TOL and w32 <= F32_TOL
