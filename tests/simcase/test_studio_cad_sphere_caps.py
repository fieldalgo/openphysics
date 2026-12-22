# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Sphere caps bounded by one circle, imported from STEP, are meshed on the sphere's lattice about that circle's
axis, with rows in to the pole inside the cap (cad_document_v9.md section 7, stage 5d).

A hand-written solid: a sphere of radius 12.7 centred at (0, 97.79, -15.875) cut by a plane normal to +y, the
cap on the +y side and a planar disc. The sphere's own placement axis is varied: along the circle's normal (as a
revolution about the axis makes it), in the cut plane with the circle's one vertex at the sphere's pole (the
layout of the public NIST FTC-06 face 351), in the plane with the vertex elsewhere, and tilted 30 degrees out
of it. The cut is through the centre (a hemisphere) or 4 mm from it (a smaller cap). The references are the
closed forms 2/3 pi r^3 and pi h^2 (3r - h) / 3 with h = r - d. The tests need the CAD worker; without it they
are skipped, not passed.
"""
import json
import math
import subprocess
from pathlib import Path

import numpy as np
import pytest
import cad_worker
import cad_enclosure_docs as E

from simcase.studio import cad_replay

HEAD = (Path(__file__).parent / "data" / "cad_step" / "c5o_sphere_r5.step").read_text(encoding="utf-8").split("#20=")[0]
CENTER, R = (0.0, 97.79, -15.875), 12.7


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


def tup(v):
    return "(" + ",".join(repr(float(x)) for x in v) + ")"


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def cap_step(axis, d, ref):
    """The solid's STEP text: sphere placement axis `axis`, the cut plane y = centre + d, the circle's vertex
    in direction `ref` from the circle's centre."""
    seed = [1.0, 0.0, 0.0] if abs(axis[0]) < 0.9 else [0.0, 1.0, 0.0]
    sref = cross(cross(axis, seed), axis)
    norm = math.sqrt(sum(x * x for x in sref))
    sref = [x / norm for x in sref]
    cc = [CENTER[0], CENTER[1] + d, CENTER[2]]
    rr = math.sqrt(R * R - d * d)
    v = [cc[i] + rr * ref[i] for i in range(3)]
    body = f"""#20=CARTESIAN_POINT('',{tup(CENTER)});
#21=DIRECTION('',{tup(axis)});
#22=DIRECTION('',{tup(sref)});
#23=AXIS2_PLACEMENT_3D('',#20,#21,#22);
#24=SPHERICAL_SURFACE('',#23,{R!r});
#25=CARTESIAN_POINT('',{tup(cc)});
#26=DIRECTION('',(0.0,1.0,0.0));
#27=DIRECTION('',{tup(ref)});
#28=AXIS2_PLACEMENT_3D('',#25,#26,#27);
#29=CIRCLE('',#28,{rr!r});
#30=CARTESIAN_POINT('',{tup(v)});
#31=VERTEX_POINT('',#30);
#32=EDGE_CURVE('',#31,#31,#29,.T.);
#33=ORIENTED_EDGE('',*,*,#32,.T.);
#34=EDGE_LOOP('',(#33));
#35=FACE_OUTER_BOUND('',#34,.T.);
#36=ADVANCED_FACE('cap',(#35),#24,.T.);
#37=ORIENTED_EDGE('',*,*,#32,.F.);
#38=EDGE_LOOP('',(#37));
#39=FACE_OUTER_BOUND('',#38,.T.);
#40=PLANE('',#28);
#41=ADVANCED_FACE('disc',(#39),#40,.F.);
#42=CLOSED_SHELL('',(#36,#41));
#43=MANIFOLD_SOLID_BREP('body3',#42);
#44=ADVANCED_BREP_SHAPE_REPRESENTATION('Acceptance part',(#43,#13),#9);
#45=SHAPE_REPRESENTATION_RELATIONSHIP('','',#18,#44);
#46=PRODUCT_RELATED_PRODUCT_CATEGORY('part','',(#14));
ENDSEC;
END-ISO-10303-21;
"""
    return HEAD + body


def imported(worker, text, *commands, workplanes=()):
    listing = json.loads(subprocess.run([worker, "--step-list"], input=json.dumps({"protocol": 8, "text": text}).encode(),
                                        capture_output=True, timeout=600, check=True).stdout)
    assert listing["ok"], listing
    solid = listing["solids"][0]
    sha256, size = cad_replay.text_digest(text)
    upgraded = cad_replay.upgrade({"format": "openphysics-cad", "version": 9, "name": "Cap", "unit": "mm", "next_id": 10,
                                   "files": [{"id": "file1", "name": "part.step", "sha256": sha256, "bytes": size, "text": text}],
                                   "workplanes": list(workplanes),
                                   "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3",
                                                 "item": solid["item"], "occurrence": solid["occurrence"]}, *commands],
                                   "materials": [], "bodies": [], "interfaces": [], "conditions": []})
    assert upgraded["ok"], upgraded
    return upgraded["document"]


def meshed(worker, text, h):
    from fastapi.testclient import TestClient
    from simcase.studio import app
    listing = json.loads(subprocess.run([worker, "--step-list"], input=json.dumps({"protocol": 8, "text": text}).encode(),
                                        capture_output=True, timeout=600, check=True).stdout)
    assert listing["ok"], listing
    solid = listing["solids"][0]
    sha256, size = cad_replay.text_digest(text)
    upgraded = cad_replay.upgrade({"format": "openphysics-cad", "version": 9, "name": "Cap", "unit": "mm", "next_id": 4,
                                   "files": [{"id": "file1", "name": "part.step", "sha256": sha256, "bytes": size, "text": text}],
                                   "workplanes": [], "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3",
                                                                   "item": solid["item"], "occurrence": solid["occurrence"]}],
                                   "materials": [], "bodies": [], "interfaces": [], "conditions": []})
    assert upgraded["ok"], upgraded
    return TestClient(app).post("/api/model3d/cad/mesh", json={"doc": upgraded["document"], "h_mm": h}).json()


TILT = math.radians(30)
CASES = {
    "axis along the circle's normal": ([0.0, 1.0, 0.0], 0.0, [0.0, 0.0, -1.0]),
    "axis in the cut plane, vertex at its pole": ([0.0, 0.0, -1.0], 0.0, [0.0, 0.0, -1.0]),
    "axis in the cut plane, vertex off its pole": ([0.0, 0.0, -1.0], 0.0, [1.0, 0.0, 0.0]),
    "axis tilted 30 degrees, vertex at the pole's side": ([0.0, math.sin(TILT), -math.cos(TILT)], 0.0, [0.0, 0.0, -1.0]),
    "axis in the cut plane, a smaller cap": ([0.0, 0.0, -1.0], 4.0, [0.0, 0.0, -1.0]),
}


@pytest.mark.parametrize("name", list(CASES))
def test_a_sphere_cap_bounded_by_one_circle_meshes(worker, name):
    """Each cap meshes at h 1 and h 0.5. The CAD volume is the closed form to 1e-9; the mesh volume lies under
    it (flat facets inside a convex surface) within 3e-3 at h 1, and its error falls at least 3 times as h
    halves (the second order of a chord)."""
    axis, d, ref = CASES[name]
    hc = R - d
    exact = math.pi * hc * hc * (3 * R - hc) / 3
    text = cap_step(axis, d, ref)
    errors = []
    for h in (1.0, 0.5):
        stats = meshed(worker, text, h).get("stats")
        assert stats, (name, h)
        assert stats["cad_volume_mm3"] == pytest.approx(exact, rel=1e-9)
        assert stats["volume_mm3"] < exact
        errors.append((exact - stats["volume_mm3"]) / exact)
    assert errors[0] < 3e-3, errors
    assert errors[0] / errors[1] > 3, errors


def removed(cx):
    """The drilled part of the hemisphere: the integral over the hole's disc (radius 2 about (cx, 0) in the cut
    plane's x and z about the centre) of the cap's height sqrt(R^2 - x^2 - z^2), by 200 x 200 Gauss-Legendre
    points in polar coordinates about the hole."""
    g, wg = np.polynomial.legendre.leggauss(200)
    rr, wr, th, wt = (g + 1) / 2 * 2.0, wg * 2.0 / 2, (g + 1) * math.pi, wg * math.pi
    radii, angles = np.meshgrid(rr, th, indexing="ij")
    x, z = cx + radii * np.cos(angles), radii * np.sin(angles)
    return float(np.sum(np.outer(wr, wt) * radii * np.sqrt(R * R - x * x - z * z)))


@pytest.mark.parametrize("cx", [0.0, 5.0])
def test_a_cap_with_a_hole_meshes(worker, cx):
    """The FTC-06 layout (sphere axis in the cut plane) with a hole of radius 2 drilled along y at x = cx. About
    the pole (cx 0) the cap is a band between two circles about the axis, with no seam joining them: its rows run
    from the equator in to the hole's rim (it was refused CAD_MESH_QUALITY `angle`, 2.84 degrees at h 1, the
    rows having been laid between the outer loop's own ends); the reference is also the closed form
    2/3 pi (R^2 - 2^2)^(3/2). Beside it (cx 5) the hole's edge is no circle about the axis and the cap keeps
    the projection. The hemisphere less `removed`."""
    from fastapi.testclient import TestClient
    from simcase.studio import app
    exact = 2 / 3 * math.pi * R ** 3 - removed(cx)
    if cx == 0.0:
        assert exact == pytest.approx(2 / 3 * math.pi * (R * R - 4) ** 1.5, rel=1e-12)
    doc = imported(worker, cap_step([0.0, 0.0, -1.0], 0.0, [0.0, 0.0, -1.0]),
                   E.circle("sketch5", "wp4", cx, -CENTER[2], 2.0, "H"),
                   {"op": "extrude", "id": "extrude6", "sketch": "sketch5", "body": "body3", "operation": "cut", "depth": 40, "flip": False},
                   workplanes=[{"id": "wp4", "origin": [0, 90, 0], "x_axis": [1, 0, 0], "normal": [0, 1, 0]}])
    errors = []
    for h in (1.0, 0.5):
        stats = TestClient(app).post("/api/model3d/cad/mesh", json={"doc": doc, "h_mm": h}).json().get("stats")
        assert stats, h
        assert stats["cad_volume_mm3"] == pytest.approx(exact, rel=1e-9)
        assert stats["volume_mm3"] < exact
        errors.append((exact - stats["volume_mm3"]) / exact)
    assert errors[0] < 3e-3, errors
    assert errors[0] / errors[1] > 3, errors
