# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A sphere's face with at most one pole is sampled on its lattice (cad_document_v9.md section 7,
stage 5d; a whole sphere with both poles from stage 5d2, test_studio_cad_whole_sphere.py).

Sampled by projection, the ball in its cup (test_studio_cad_curved_quality.py's ball_cup) had
contact triangles of 4.9 to 5.0 degrees near the sphere's pole at a curve tolerance of 0.01, and its
mesh a smallest V / h³ of 3.45e-9 at h = 2 (below the corpus's K2 floor, 1e-6). On the lattice its
rows are circles of latitude about the pole, each with the count per turn of a cone's row of its
radius and a phase that shares no plane of symmetry with the row before; the pole is one sample;
the triangulation is the Delaunay one in the stereographic plane about the pole, which keeps the
sphere's circles circles. The step is at most √(4 R tol): a sphere curves both ways, so a
triangle's middle lies farther from it than its sides.

The tests need OPENPHYSICS_CAD_WORKER and the compiled mesher; without them they are skipped, not
passed.
"""
import copy
import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent / "lib"))
from cad_curved_models import ball_cup  # noqa: E402

from simcase.studio import cad_mesh  # noqa: E402

#: the sliver floor of case K2 (tests/simcase/cad_part_cases.json)
K2_FLOOR = 1e-6
#: the smallest angle of a triangle on a lattice (version 9 section 7)
MIN_ANGLE = 15.0
SIZES = [(2.0, None), (1.0, None), (0.5, None), (2.0, 0.05), (2.0, 0.01), (1.0, 0.01), (0.5, 0.01)]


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


def contact(h, tol):
    prepared, refusal = cad_mesh.prepare(copy.deepcopy(ball_cup()), h, tol)
    assert refusal is None, refusal
    entries = [c for c in prepared["solid"]["plc"]["curved"] if c["tag"].startswith("~")]
    assert len(entries) == 1, entries
    return entries[0], prepared["settings"].get("curve_tolerance_mm")


@pytest.mark.parametrize("h,tol", SIZES)
def test_the_ball_cup_contact_is_on_the_sphere_lattice(native, h, tol):
    entry, used = contact(h, tol)
    assert (entry["surface"], entry["sampling"]) == ("sphere", "lattice"), entry
    assert entry["min_angle_deg"] >= MIN_ANGLE, entry
    limit = used if used is not None else min(0.1, h)
    assert entry["deviation_mm"] <= limit * (1 + 1e-9), entry


@pytest.mark.parametrize("h,tol", SIZES)
def test_the_ball_cup_meshes_above_the_k2_floor(native, h, tol):
    cad_mesh._cache.clear()
    reply = cad_mesh.generate(copy.deepcopy(ball_cup()), h, tol, jobs=Jobs())
    assert reply["ok"], reply
    mesh = cad_mesh.unpack_mesh(reply["volume_mesh"])
    p = mesh["nodes_m"][mesh["tetrahedra"]] * 1e3
    assert (np.linalg.det(p[:, 1:] - p[:, :1]) / 6 / h ** 3).min() >= K2_FLOOR
