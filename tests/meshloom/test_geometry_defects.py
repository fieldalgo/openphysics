# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Inputs from the 3D geometry engine on which meshloom hung or failed (2026-11-27).

Each case runs ``generate3d`` in a child process with a time limit, since the failure
being guarded against is a hang. It must end either in a mesh that passes V1 (exact
orient3d > 0 on the doubles), the V2 contract checks and V3(b) (the nodes of each
boundary face lie in their facet's plane), or in a ``RefineError`` that names the thin
facet, without coming near the limit.

- ``seed55``: two facets that share an edge and lie one rounding apart from one plane
  met at a dihedral angle refinement read as "parallel planes", so the small-angle rule
  did not apply and points on each facet split the other's subfacets without end.
- ``seed42``, ``seed46``, ``strip``, ``gap``: a facet with two input edges 0.4 pm to
  862 pm apart. Refinement would need far more points there than the cap; it now says so
  before it starts instead of reaching the cap point by point.
- ``seed11``, ``seed171``: hung and failed with "subfacet ... is degenerate in doubles"
  on the geometry branch's build; they mesh on main since earlier changes, kept here.
- ``on_edge`` (a readiness-generator terrain, E2E): failed with "subfacet ... is degenerate
  in doubles". A right triangle's circumcentre on its hypotenuse rounded to the far side;
  the Delaunay cavity could not be inserted, and the minimal cavity split that side alone,
  leaving a subfacet whose area is a rounding error. Such a point is now not inserted.
- ``corner`` (a readiness-generator terrain): wall segments meeting at 0.57 and 0.67 degrees;
  splitting towards the corner does not end. Points used to meet in doubles there, ending in
  "subfacet ... is degenerate in doubles" naming the vertex and the angle; the size floor
  (1e-9 of the bounding-box diagonal) then stopped the splitting there, and since the
  protecting balls of the sharp apexes it ends above the floor; the input meshes, its
  smallest dihedral angle the input's 0.574 degrees.
- ``prism33`` (a G1-P prism set, seed 33): meshed in 1.4 s before meshloom's points clear of
  unsplit subfacets; with them, those points and the refinement they called for fed each other
  (after 90 s 3,431 such points and 8,295 volume points). Their number is now bounded by the
  boundary's points.
- ``seed4``: failed with "subfacet ... is degenerate in doubles". Two subfacets of one wall
  share a circumcircle; the second's circumcentre came out a few ulps from the vertex the
  first had placed there, was inserted, and the skinny subfacets on that 1e-19 edge split
  until three points met in doubles. A facet point within its rounding of a vertex is now
  that vertex.

``on_edge`` also has caps: two of its input triangles are nearly flat (folded by less than
15°) along a shared edge, and a tetrahedron between them with both as faces is a sliver
the improvement passes left (smallest dihedral angle 0.011° before cap removal). Cap
removal replaces the ring of its interior edge by the star of a new point.
"""

import functools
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
from geometry_defect_cases import CASES, CORNER_SHA256, ON_EDGE_SHA256, corner_case, on_edge_case  # noqa: E402

# seconds: the meshes take 5-25 s on a 2026 cloud runner; the errors are immediate
LIMIT = 300
ERROR_LIMIT = 60


def check(m, case):
    """V1, the V2 contract and V3(b); returns a reason or ''."""
    from fractions import Fraction as F
    q = [[F(x) for x in p] for p in m["nodes"].tolist()]
    tets = m["tetrahedra"].tolist()

    def det(a, b, c, d):
        u, v, w = ([q[x][i] - q[a][i] for i in range(3)] for x in (b, c, d))
        return u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0]) + \
            u[2] * (v[0] * w[1] - v[1] * w[0])

    if any(det(*t) <= 0 for t in tets):
        return "V1"
    owners = {}
    for t in tets:
        for i in range(4):
            owners.setdefault(tuple(sorted(t[:i] + t[i + 1:])), []).append(t[i])
    if any(len(o) > 2 for o in owners.values()):
        return "V2 face in three tetrahedra"
    exterior = sorted(f for f, o in owners.items() if len(o) == 1)
    tagged = sorted(tuple(sorted(f)) for fs in m["boundary_faces"].values() for f in fs.tolist())
    if exterior != tagged:
        return "V2 boundary faces"
    if sorted(np.unique(m["tetrahedra"]).tolist()) != list(range(len(q))):
        return "V2 orphans"
    if set(m["regions"].tolist()) != set(range(len(m["region_names"]))):
        return "V2 regions"
    # V3(b): a boundary face's nodes lie in its facet's plane, within the rounding of doubles
    pts = np.asarray(case["points"])
    diag = float(np.linalg.norm(pts.max(0) - pts.min(0)))
    for tag, faces in m["boundary_faces"].items():
        loop = case["facets"][int(tag[1:])][0]
        P = [[F(x) for x in pts[i]] for i in loop]
        n = [F(0)] * 3
        for a, b in zip(P, P[1:] + P[:1]):
            n = [n[0] + a[1] * b[2] - a[2] * b[1], n[1] + a[2] * b[0] - a[0] * b[2], n[2] + a[0] * b[1] - a[1] * b[0]]
        nn = float(sum(c * c for c in n)) ** 0.5
        for x in set(faces.ravel().tolist()):
            d = sum(ni * (qi - oi) for ni, qi, oi in zip(n, q[x], P[0]))
            if abs(float(d)) / nn > 4 * 2.0 ** -52 * diag:
                return f"V3(b) facet {tag}"
    return ""


def min_dihedral(m):
    """Smallest dihedral angle of the mesh in degrees (doubles)."""
    p = np.asarray(m["nodes"], dtype=float)[np.asarray(m["tetrahedra"])]
    best = np.inf
    for i, j, k, l in [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2), (1, 2, 0, 3), (1, 3, 0, 2), (2, 3, 0, 1)]:
        e = p[:, j] - p[:, i]
        n1, n2 = np.cross(e, p[:, k] - p[:, i]), np.cross(e, p[:, l] - p[:, i])
        c = (n1 * n2).sum(1) / np.sqrt((n1 * n1).sum(1) * (n2 * n2).sum(1))
        best = min(best, float(np.degrees(np.arccos(np.clip(c, -1.0, 1.0))).min()))
    return best


class _Unprotected:
    """The compiled kernel with refinement's protecting balls at sharp apexes turned off
    (``mesh_plc``'s ``protect_apexes``, which meshloom's API never passes)."""

    def __init__(self, kernel):
        self._kernel = kernel

    def __getattr__(self, name):
        return getattr(self._kernel, name)

    def mesh_plc(self, *args, **kwargs):
        return self._kernel.mesh_plc(*args, protect_apexes=False, **kwargs)


def run_child(name):
    """Child process: one JSON line with the outcome of case `name` (``corner_unprotected``: the
    corner case without the protecting balls)."""
    from meshloom import RefineError
    if name == "corner_unprotected":
        import meshloom._core as core
        core._kernel = _Unprotected(core._kernel)
        name = "corner"
    case = {"on_edge": on_edge_case, "corner": corner_case}[name]()[0] if name in ("on_edge", "corner") else CASES[name]
    try:
        m = meshloom.generate3d(np.array(case["points"], dtype=float), case["facets"], h=case["h"],
                                domain=case.get("domain", "regions"), region_points=case["region_points"],
                                facet_tags=[f"f{i}" for i in range(len(case["facets"]))],
                                max_points=case["max_points"])
        out = {"outcome": "mesh", "invalid": check(m, case), "regions": len(m["region_names"]),
               "min_dihedral": min_dihedral(m), "cap_targets": m["stats"]["cap_targets"],
               "cap_removals": m["stats"]["cap_removals"], "floor_skips": m["stats"]["floor_skips"],
               "off_locked_points": m["stats"]["off_locked_points"], "volume_points": m["stats"]["volume_points"],
               "boundary_points": len(case["points"]) + m["stats"]["segment_points"] + m["stats"]["facet_points"]}
    except RefineError as e:
        out = {"outcome": "RefineError", "msg": str(e)}
    except BaseException as e:  # anything else, panics included
        out = {"outcome": type(e).__name__, "msg": str(e)[:500]}
    print(json.dumps(out), flush=True)


@functools.lru_cache(maxsize=None)
def outcome(name, limit):
    here = Path(__file__).resolve()
    code = (f"import sys; sys.path.insert(0, {str(here.parent)!r}); import child_kernel; child_kernel.report(); "
            f"import {here.stem} as t; t.run_child({name!r})")
    try:
        proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, encoding="utf-8",
                              timeout=limit, env=child_kernel.env())
    except subprocess.TimeoutExpired:
        pytest.fail(f"hang: case {name} did not end within {limit} s")
    out = child_kernel.check(proc.stdout, proc.returncode, proc.stderr)
    return json.loads(out.strip().splitlines()[-1])


@pytest.mark.parametrize("name", ["seed55", "seed11", "seed171", "seed4"])
def test_meshes(name):
    r = outcome(name, LIMIT)
    assert r["outcome"] == "mesh", r
    assert r["invalid"] == "", r
    assert r["regions"] == len({n for _, n in CASES[name]["region_points"]}), r


def test_points_clear_of_subfacets_do_not_feed_refinement():
    # the counts, not the time, are the check: 436 volume points before those points existed,
    # 8,295 (and growing) after 90 s with them bounded by the other points; the case's cap of
    # 5,000 points turns such a runaway into a RefineError
    r = outcome("prism33", LIMIT)
    assert r["outcome"] == "mesh", r
    assert r["invalid"] == "", r
    assert r["regions"] == len({n for _, n in CASES["prism33"]["region_points"]}), r
    assert r["off_locked_points"] <= 0.5 * r["boundary_points"], r
    assert r["volume_points"] <= 2500, r


def test_a_facet_point_on_an_edge_is_not_inserted_into_one_side():
    case, sha = on_edge_case()
    assert sha == ON_EDGE_SHA256, "the readiness generator changed: rebuild this case from the old commit"
    r = outcome("on_edge", LIMIT)
    assert r["outcome"] == "mesh", r
    assert r["invalid"] == "", r


def test_caps_between_nearly_flat_facets_are_removed():
    r = outcome("on_edge", LIMIT)  # the same child run as the test above
    assert r["outcome"] == "mesh", r
    assert r["cap_targets"] >= 1 and r["cap_removals"] >= 1, r
    # without cap removal the smallest dihedral angle here is 0.011 degrees (two below 1)
    assert r["min_dihedral"] > 1.0, r


def test_a_cascade_at_a_small_corner_ends_above_the_size_floor():
    # until 2026-12-19 a RefineError naming input vertex 615, "the apex of a small input angle (its segments
    # meet at 0.574 degrees at the least), met in doubles"; from then the size floor stopped the cascade (41
    # splits); since 2026-12-21 the protecting balls of the sharp apexes stop it before the floor
    case, sha = corner_case()
    assert sha == CORNER_SHA256, "the readiness generator changed: rebuild this case from the old commit"
    r = outcome("corner", ERROR_LIMIT)
    assert r["outcome"] == "mesh", r
    assert r["invalid"] == "", r
    assert r["floor_skips"] == 0, r
    # no tetrahedron is better shaped than the input's angle at the corner, and none is worse
    assert abs(r["min_dihedral"] - 0.574) < 5e-4, r


def test_the_size_floor_stops_the_corner_cascade_without_the_protecting_balls():
    # the size floor is the safeguard behind the protecting balls: with them off, the cascade at the
    # corner runs down to the floor (41 splits stopped there when the balls landed) and the input
    # still meshes, valid, its smallest dihedral angle the input's
    r = outcome("corner_unprotected", ERROR_LIMIT)
    assert r["outcome"] == "mesh", r
    assert r["invalid"] == "", r
    assert r["floor_skips"] >= 1, r
    assert abs(r["min_dihedral"] - 0.574) < 5e-4, r


@pytest.mark.parametrize("name, facet, edges", [
    ("seed42", 24, "8-9 and 10-11"),
    ("seed46", 26, "18-19 and 20-21"),
    ("strip", 8, "8-9 and 10-11"),
    ("gap", 0, "12-14 and 8-10"),
])
def test_thin_facet_is_refused(name, facet, edges):
    r = outcome(name, ERROR_LIMIT)
    assert r["outcome"] == "RefineError", r
    assert f"facet {facet} is thin: its input edges {edges} are" in r["msg"], r
    assert "more than the cap of 600000 (max_points)" in r["msg"], r
