# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The stage 5 external part X3 (NIST CTC-05, tests/simcase/data/cad_step/nist) meshes at h 8 to 20.

X3 has four corners where a cylinder face of radius 203.2 mm (faces 3393, 3410, 5903 and 5919),
two tori of tube radius 6.35 mm and a plane meet, with a CAD edge of 0.205 mm between them. The
line edge along the plane is graded from that short edge (sample.rs, resample). The curved
edge it meets (the cylinder and a torus intersecting, 9.7 mm) is not sampled again, so it stayed
one segment. The cylinder's corner is a thin wedge that has no room for lattice points, and it
was fanned from the graded samples to that segment's far end: triangles of 1.08 to 2.5 degrees.
The mesher then failed in recovery at h 10 (a Steiner point on that fan's diagonal could not be
moved) and in its sliver check at h 11, 12 and 14, or failed by chance once tori 300 mm away
were sampled differently. A curved edge that bounds a lattice piece is now graded beside a much
shorter edge as a line is (Sampler::graded_splits), and the corners' smallest angles are 11.06 to
11.75 degrees (11.06 to 12.21 over h 8, 10, 12, 15 and 20).

The meshes go through cad_mesh.build's checks (contract section 8: the sliver ratio, areas,
volume, orientation). K2's floor on V / h_loc^3 (1e-6) is not asserted. X3 has no mesh step in
the corpus. A 0.205 mm edge at h 10 is at the floor's bound even for a regular tetrahedron (edge
at least 0.0204 h). The smallest ratios measured are 1.9e-6 (h 8), 9.6e-7 (h 10), 1.3e-7 (h 12),
6.7e-8 (h 15) and 1.1e-7 (h 20); at h 10 the worst one is at a torus face's 3 degree cusp beside
that edge. Each run prints its ratio.

The tests need OPENPHYSICS_CAD_WORKER and the compiled mesher; without them they are skipped,
not passed. Each one takes about a minute (the worker's PLC and 35 to 50 s of meshing), so they
are marked slow.
"""
import copy
import json
import os
import shutil
from pathlib import Path

import numpy as np
import pytest

from simcase.studio import cad_limits, cad_mesh, cad_replay

HERE = Path(__file__).parent
ROOT = HERE.parents[1]
CORPUS = json.loads((HERE / "cad_part_cases.json").read_text())["fixtures"]
#: the closed solid of the file, as case X3 imports it (MANIFOLD_SOLID_BREP #6534)
ITEM = 6534
#: the cylinder faces at the four corners, and their smallest angle with the grading (11.06 to
#: 12.21 degrees over the sizes below; 1.08 to 2.5 at h 10 and 12 before)
CORNERS = ("3393", "3410", "5903", "5919")
CORNER_MIN_ANGLE = 10.0
#: the band of meshed count over expected count measured on the calibration meshes (cad_limits,
#: 0.789 to 1.854; the factor is its top, rounded up). The expected count's surface grading term (cad_stage7c.md
#: section 3.1) brings X3 into it: 1.14 to 1.37 over h 8 to 20, against 1.88 to 9.78 without it.
COUNT_BAND = (0.789, cad_limits.ESTIMATE_FACTOR)


@pytest.fixture
def worker():
    if not (os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")):
        pytest.skip("Pinned CAD worker required")


@pytest.fixture
def native(worker):
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Compiled mesher required")


def x3_document():
    """Case X3's document after its import step: the fixture with the file's text, and the import of
    its closed solid as body3."""
    doc = copy.deepcopy(CORPUS["nist_ctc_05"])
    entry = doc["files"][0]
    path = ROOT / entry.pop("path")
    entry["text"] = path.read_bytes().decode()
    doc["commands"] = [{"op": "import", "id": "import2", "file": entry["id"], "body": "body3", "item": ITEM,
                        "occurrence": [0]}]
    doc["next_id"] = 4
    return doc


@pytest.mark.slow
@pytest.mark.parametrize("h", [8.0, 10.0, 20.0])
def test_every_face_of_x3_is_in_its_plc_under_its_own_name(worker, h):
    """Torus face 4480 (3.71 mm²) meets torus 4448 at a small angle; the kernel's interior point of
    4480 was 0.6 µm from 4448's surface, which the kernel reads as distance 0, and the face was named
    4448: the PLC had no facet tagged 4480 and 148 curved entries for 146 curved faces."""
    doc = x3_document()
    faces = cad_replay.faces_of(cad_replay.replay(copy.deepcopy(doc)))
    plc = cad_replay.replay(doc, for_mesh=True, h_mm=h)["plc"]
    assert {f["reference"] for f in faces} == set(plc["tags"])
    surface = {f["reference"]: f["surface"] for f in faces}
    # a tilted planar face sampled into triangles is listed too, as a plane (14 of them at h 20)
    curved = {c["tag"]: c["surface"] for c in plc["curved"]}
    assert {t: surface[t] for t in curved} == curved
    assert {t for t, s in surface.items() if s != "plane"} <= set(curved)
    assert curved["body3/import2/face/4480"] == "torus"


@pytest.mark.slow
@pytest.mark.parametrize("h", [8.0, 10.0, 12.0, 15.0, 20.0])
def test_x3_meshes(native, h):
    prepared, refusal = cad_mesh.prepare(x3_document(), h)
    assert refusal is None, refusal
    solid = prepared["solid"]
    curved = {c["tag"].rsplit("/", 1)[-1]: c for c in solid["plc"]["curved"]}
    for face in CORNERS:
        assert curved[face]["sampling"] == "lattice", curved[face]
        assert curved[face]["min_angle_deg"] >= CORNER_MIN_ANGLE, curved[face]
    built = cad_mesh.build(solid, prepared["doc"], prepared["settings"])
    p = built["nodes_m"][built["tetrahedra"]] * 1e3
    volumes = np.linalg.det(p[:, 1:] - p[:, :1]) / 6
    plc = cad_mesh.Plc(solid)
    sizes = cad_mesh.SizeField(prepared["doc"], plc, h)
    ratio = float((volumes / sizes.at(p.mean(axis=1), plc.bodies[0]) ** 3).min())
    expected = cad_mesh.estimate_tetrahedra(plc, sizes)
    count = len(built["tetrahedra"]) / expected
    print(f"X3 h {h}: {len(built['tetrahedra'])} tetrahedra, expected {expected:.0f} (x {count:.3f}), "
          f"min V/h_loc^3 {ratio:.3e}, corners {[round(curved[f]['min_angle_deg'], 2) for f in CORNERS]}")
    assert ratio >= cad_mesh.SLIVER_RATIO
    assert COUNT_BAND[0] <= count <= COUNT_BAND[1]
