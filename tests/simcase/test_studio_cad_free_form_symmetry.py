# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A free-form face's samples move along it to break a model's mirror symmetry (cad_document_v9.md
section 7, stage 5d).

The part corpus's MQ5b (track B's STEP probe: a loft of 2 mm squares at z = 0 and 2 through one
control point at (0, 0, 1), four B-spline sides) is symmetric about the planes x = y and z = 1. Its
sides are sampled as mirror images of each other, and two samples with their mirror images are four
points on one circle in one plane. At h = 0.5 the mesher filled such a set with a flat tetrahedron,
V / h³ 4e-17, refused as sliver, since the chart sampling (stage 5c, c8ac286e4) changed the points'
last bits by 3e-14 mm; before it the same PLC meshed with 8.79e-4 and 2.88e-4. Each sample inside a
free-form face now moves along it by 1 % of its shortest side, on its chart.

The document is in data/loft_smooth_squares_2_1_2.json (the probe's STEP text and its import).
The tests need OPENPHYSICS_CAD_WORKER and the compiled mesher; without them they are skipped, not
passed.
"""
import copy
import json
import os
import shutil
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

from simcase.studio import cad_mesh

#: the sliver floor of case K2 (tests/simcase/cad_part_cases.json)
K2_FLOOR = 1e-6
DOC = json.loads((Path(__file__).parent / "data" / "loft_smooth_squares_2_1_2.json").read_text())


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


@pytest.mark.parametrize("tol", [None, 0.01])
def test_the_symmetric_loft_meshes_at_h_half(native, tol):
    cad_mesh._cache.clear()
    reply = cad_mesh.generate(copy.deepcopy(DOC), 0.5, tol, jobs=Jobs())
    assert reply["ok"], reply
    mesh = cad_mesh.unpack_mesh(reply["volume_mesh"])
    p = mesh["nodes_m"][mesh["tetrahedra"]] * 1e3
    assert (np.linalg.det(p[:, 1:] - p[:, :1]) / 6 / 0.5 ** 3).min() >= K2_FLOOR


@pytest.mark.parametrize("h,tol", [(0.5, None), (0.5, 0.01), (1.0, None), (2.0, 0.01)])
def test_the_moved_samples_stay_on_the_faces_and_the_boundary_closed(native, h, tol):
    prepared, refusal = cad_mesh.prepare(copy.deepcopy(DOC), h, tol)
    assert refusal is None, refusal
    plc = prepared["solid"]["plc"]
    limit = tol if tol is not None else min(0.1, h)
    for c in plc["curved"]:
        assert c["surface"] == "other" and c["deviation_mm"] <= limit * (1 + 1e-9), c
    # every side of every facet is a side of exactly one other facet: the faces share their edges'
    # samples, and no sample moved off an edge
    sides = Counter()
    for facet in plc["facets"]:
        for loop in facet:
            for a, b in zip(loop, loop[1:] + loop[:1]):
                sides[(min(a, b), max(a, b))] += 1
    assert set(sides.values()) == {2}, Counter(sides.values())


def test_the_samples_are_not_mirror_images(native):
    """Across the plane x = y no interior sample of a side has its mirror image among the samples."""
    prepared, refusal = cad_mesh.prepare(copy.deepcopy(DOC), 0.5, None)
    assert refusal is None, refusal
    p = np.array(prepared["solid"]["plc"]["vertices_mm"])
    interior = p[(np.abs(p[:, 2]) > 1e-9) & (np.abs(p[:, 2] - 2) > 1e-9) & (np.abs(p[:, 0] - p[:, 1]) > 1e-6)
                 & (np.abs(p[:, 0] + p[:, 1]) > 1e-6)]
    mirrored = interior[:, [1, 0, 2]]
    nearest = np.array([np.sqrt(((p - q) ** 2).sum(1)).min() for q in mirrored])
    # samples on the faces' edges stay where they are; the interior ones moved by 1 % of a side
    assert (nearest < 1e-9).mean() < 0.5, (nearest < 1e-9).mean()
