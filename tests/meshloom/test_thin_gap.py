# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Thin gaps between facets (2026-11-29): two parts of the input a gap d apart with no facet
joining them, where no small-angle rule applies, end at once in a ``RefineError`` that names
the parts and the estimate; refinement used to run to the point cap there, point by point.

Inputs are in ``thin_gap_cases``; d is relative to the bounding-box diagonal.

- Refused (without the check they reached the cap in 23 to 98 s, or ran past 600 s):
  parallel faces (``box_in_box``), free concentric shells (``shells``) and an edge over a
  slab at 71.6 degrees (``wedge``), at 1e-6, 1e-8 and 1e-10.
- Meshed (controls): the same inputs where refinement ends under the cap without the check
  (``box_in_box`` at 1e-2 and 3e-3, ``wedge`` at 1e-4), a locked sphere near a box face at
  1e-10 (the facet-facet small-angle rule applies), a wedge at 45 degrees and an edge that
  only touches the gap at one end (``tilt``), both at 1e-10, and a box standing on a larger box
  (a facet inside a coplanar facet, a rounding from it in doubles). Each mesh passes V1 (exact
  orient3d > 0) and its boundary faces are the faces of one tetrahedron.

The estimate is not a proven bound; measured, refinement needed 1.5 to 4 times as many points
(lab study ``meshloom-thin-gap``).
"""

import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import child_kernel  # noqa: E402
import thin_gap_cases as C  # noqa: E402

# seconds: the refusals are immediate; without the check these inputs took 23 s to hours
LIMIT = 60


def run_child(name, rel, kwargs):
    """Child process: one JSON line with the outcome of case `name` at `rel`."""
    try:
        meshloom.generate3d(**getattr(C, name)(rel, **kwargs))
        out = {"outcome": "mesh"}
    except meshloom.RefineError as e:
        out = {"outcome": "RefineError", "msg": str(e)}
    print(json.dumps(out), flush=True)


def outcome(name, rel, **kwargs):
    here = Path(__file__).resolve()
    code = (f"import sys; sys.path.insert(0, {str(here.parent)!r}); import child_kernel; child_kernel.report(); "
            f"import {here.stem} as t; t.run_child({name!r}, {rel!r}, {kwargs!r})")
    try:
        proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, encoding="utf-8",
                              timeout=LIMIT, env=child_kernel.env())
    except subprocess.TimeoutExpired:
        pytest.fail(f"case {name} at {rel} did not end within {LIMIT} s")
    out = child_kernel.check(proc.stdout, proc.returncode, proc.stderr)
    return json.loads(out.strip().splitlines()[-1])


@pytest.mark.parametrize("rel", [1e-6, 1e-8, 1e-10])
@pytest.mark.parametrize("name, kwargs, says", [
    ("box_in_box", {}, "facets 0 and 6 are parallel and"),
    ("shells", {}, "are parallel and"),
    ("wedge", {}, "runs"),
])
def test_refused(name, kwargs, says, rel):
    r = outcome(name, rel, **kwargs)
    assert r["outcome"] == "RefineError", r
    assert r["msg"].startswith("thin gap: ") and says in r["msg"], r
    assert "with no facet joining them" in r["msg"] and "(max_points)" in r["msg"], r


def valid(m):
    from fractions import Fraction as F
    q = [[F(x) for x in p] for p in m["nodes"].tolist()]
    for a, b, c, d in m["tetrahedra"].tolist():
        u, v, w = ([q[x][i] - q[a][i] for i in range(3)] for x in (b, c, d))
        if u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0]) + u[2] * (v[0] * w[1] - v[1] * w[0]) <= 0:
            return False
    owners = {}
    for t in m["tetrahedra"].tolist():
        for i in range(4):
            owners.setdefault(tuple(sorted(t[:i] + t[i + 1:])), []).append(t[i])
    exterior = sorted(f for f, o in owners.items() if len(o) == 1)
    tagged = sorted(tuple(sorted(f)) for fs in m["boundary_faces"].values() for f in fs.tolist())
    return exterior == tagged and all(len(o) <= 2 for o in owners.values())


@pytest.mark.parametrize("name, rel, kwargs", [
    ("box_in_box", 1e-2, {}),
    ("box_in_box", 3e-3, {}),
    ("wedge", 1e-4, {}),
    ("sphere_near_face", 1e-10, {}),
    ("wedge", 1e-10, {"angle": 45.0}),
    ("wedge", 1e-10, {"tilt": 0.15}),
    ("box_on_box", 0.0, {}),            # a facet inside a coplanar facet: one plane, no gap
])
def test_meshed(name, rel, kwargs):
    m = meshloom.generate3d(**getattr(C, name)(rel, **kwargs))
    assert valid(m)
