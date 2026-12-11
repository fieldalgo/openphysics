# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cones that meet at a rim mesh above the sliver floor of case K2 (cad_document_v8.md section 7).

Two cones that meet at their narrow rim make an hourglass. When their faces were first sampled on the
lattice, the rows beside the rim lay in phase on both sides, and every row was an exact circle. The
rows then formed isosceles trapezoids (four points on one circle). Near the neck the sphere tangent
to the cone along a row held no other sample, so the whole row was one flat Delaunay cell. Either
way the mesher left flat tetrahedra, and the route refused the model with CAD_MESH_QUALITY sliver
(min V/h^3 1e-16 to 1e-18). The models and combinations are those of track B's review of the cone
lattice:

- the symmetric hourglass (5,0),(2,3),(5,6) at sizes 2, 1 and 0.5 mm, with and without a curve
  tolerance of 0.01 mm;
- two asymmetric hourglasses, (5,0),(2,3),(5,7) and (5,0),(2,3),(4,6), at sizes 2 and 1.

Each profile, as (radius, height) pairs, is closed along the axis and revolved a full turn about y.
Every mesh must be accepted, and its smallest V/h^3 must be at least 1e-6, the floor of case K2.
With h_loc <= h, V/h^3 is the stricter ratio. The test needs OPENPHYSICS_CAD_WORKER and the compiled
mesher; without them it is skipped, not passed.

Narrow necks, from the margin check that followed B's review, at curve tolerance 0.01:
- 5 -> 1.5 -> 5 over 6 mm at size 2 must hold the floor (1.3e-6 measured; version 6 sampling gives
  8.1e-7);
- 4 -> 1 -> 4 over 4 mm at size 1 must hold it too (2.0e-6; version 6: 1.8e-6).
At size 2 the 4 -> 1 -> 4 neck was below the floor with the stage 5b lattice and with version 6
sampling (2.6e-7 and 2.3e-7), the open item of cad_document_v8.md section 12 (case T4). With each
row's own count and the rows graded by their own step (cad_document_v9.md section 7) it is 1.7e-4,
and it is held to the floor here.

Every triangle of a cone face in the PLC has a smallest angle of at least 15 degrees (version 9
section 7; the cone bounds of the part corpus assume no flatter triangle at the face's boundary than
inside it). A frustum r 5 -> 0.5 over 6 mm at size 2 and curve tolerance 0.01 has fewer tetrahedra
than version 6 sampling gave it (15,690): the stage 5b lattice gave 31,725, a step set by the face's
least radius everywhere; graded rows give 4,794.
"""
import os
import shutil

import numpy as np
import pytest

from simcase.studio import cad_mesh

#: the sliver floor of case K2 (tests/simcase/cad_part_cases.json)
K2_FLOOR = 1e-6

HOURGLASSES = {
    "symmetric": [(5, 0), (2, 3), (5, 6)],
    "taller top": [(5, 0), (2, 3), (5, 7)],
    "narrower top": [(5, 0), (2, 3), (4, 6)],
}
NECKS = {
    "neck 5-1.5-5": [(5, 0), (1.5, 3), (5, 6)],
    "neck 4-1-4": [(4, 0), (1, 2), (4, 4)],
}
OTHERS = {
    "frustum 5-0.5": [(5, 0), (0.5, 6)],
    "pin r1": [(1, 0), (1, 5), (5, 7), (5, 8)],
}
PROFILES = {**HOURGLASSES, **NECKS, **OTHERS}
#: the smallest angle of a cone triangle, degrees
MIN_ANGLE = 15.0
CASES = ([("symmetric", h, tol) for h in (2.0, 1.0, 0.5) for tol in (None, 0.01)]
         + [(name, h, tol) for name in ("taller top", "narrower top") for h in (2.0, 1.0) for tol in (None, 0.01)]
         + [("neck 5-1.5-5", 2.0, 0.01), ("neck 4-1-4", 1.0, 0.01), ("neck 4-1-4", 2.0, 0.01)])


def revolved(profile):
    """A version 5 document: the profile closed along the axis (x = 0) in a fully constrained sketch
    on XY, revolved 360 degrees about y."""
    pts = [(0, profile[0][1])] + list(profile) + [(0, profile[-1][1])]
    ids = [f"p{i}" for i in range(len(pts))]
    constraints = []
    for i, (x, y) in enumerate(pts):
        constraints.append(dict(id=f"cx{i}", kind="coordinate", point=ids[i], axis="x", value=float(x)))
        constraints.append(dict(id=f"cy{i}", kind="coordinate", point=ids[i], axis="y", value=float(y)))
    sketch = dict(op="sketch", id="sketch1", plane="XY",
                  points=[dict(id=ids[i], xy=[x + 0.01, y]) for i, (x, y) in enumerate(pts)],
                  lines=[dict(id=f"l{i}", start=ids[i], end=ids[(i + 1) % len(pts)]) for i in range(len(pts))],
                  arcs=[], circles=[], constraints=constraints)
    revolve = dict(op="revolve", id="revolve2", sketch="sketch1", body="body3", operation="new", axis="y",
                   angle=360, flip=False)
    return dict(format="openphysics-cad", version=5, name="Hourglass", unit="mm", next_id=100, workplanes=[],
                commands=[sketch, revolve], conditions=[])


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture
def native():
    worker = os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")
    if not worker or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def test_the_profiles_are_closed_and_fully_constrained():
    doc = revolved(HOURGLASSES["symmetric"])
    sketch = doc["commands"][0]
    assert [p["id"] for p in sketch["points"]] == ["p0", "p1", "p2", "p3", "p4"]
    assert len(sketch["constraints"]) == 2 * len(sketch["points"])
    assert sketch["lines"][-1] == dict(id="l4", start="p4", end="p0")


@pytest.mark.parametrize("name,h,tol", CASES)
def test_hourglass_meshes_above_the_k2_floor(native, name, h, tol):
    cad_mesh._cache.clear()
    reply = cad_mesh.generate(revolved(PROFILES[name]), h, tol, jobs=Jobs())
    assert reply["ok"], reply
    mesh = cad_mesh.unpack_mesh(reply["volume_mesh"])
    p = mesh["nodes_m"][mesh["tetrahedra"]] * 1e3
    ratio = (np.linalg.det(p[:, 1:] - p[:, :1]) / 6 / h ** 3).min()
    assert ratio >= K2_FLOOR, ratio


def cone_triangles(profile, h, tol):
    """The corners (k, 3, 3) of the PLC triangles of each cone face of the revolved profile, by tag."""
    prepared, refusal = cad_mesh.prepare(revolved(profile), h, tol)
    assert refusal is None, refusal
    plc = cad_mesh.Plc(prepared["solid"])
    pts = [(0, profile[0][1])] + list(profile) + [(0, profile[-1][1])]
    out = {}
    for k in range(len(pts) - 1):
        (ra, ya), (rb, yb) = pts[k], pts[k + 1]
        if ra != rb and ya != yb:
            tag = next(t for t in plc.tags if t.endswith(f"/l{k}"))
            out[tag] = plc.tag_triangles(tag)
    return out


@pytest.mark.parametrize("tol", [None, 0.01])
@pytest.mark.parametrize("h", [2.0, 1.0])
@pytest.mark.parametrize("name", list(PROFILES))
def test_cone_triangles_are_no_flatter_than_15_degrees(native, name, h, tol):
    for tag, p in cone_triangles(PROFILES[name], h, tol).items():
        assert len(p), tag
        smallest = np.full(len(p), 180.0)
        for i in range(3):
            u, v = p[:, (i + 1) % 3] - p[:, i], p[:, (i + 2) % 3] - p[:, i]
            cos = (u * v).sum(1) / np.linalg.norm(u, axis=1) / np.linalg.norm(v, axis=1)
            smallest = np.minimum(smallest, np.degrees(np.arccos(np.clip(cos, -1, 1))))
        assert smallest.min() >= MIN_ANGLE, (tag, float(smallest.min()))


def test_a_frustum_with_a_tolerance_has_fewer_tetrahedra_than_version_6_sampling(native):
    cad_mesh._cache.clear()
    reply = cad_mesh.generate(revolved(OTHERS["frustum 5-0.5"]), 2.0, 0.01, jobs=Jobs())
    assert reply["ok"], reply
    mesh = cad_mesh.unpack_mesh(reply["volume_mesh"])
    assert len(mesh["tetrahedra"]) < 15690, len(mesh["tetrahedra"])
