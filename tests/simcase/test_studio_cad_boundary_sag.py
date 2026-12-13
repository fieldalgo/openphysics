# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Each curved entry of the PLC gives `boundary_sag_mm`, the largest chord sag of its sampled
segments along curved edges (cad_document_v9.md section 7, decided for stage 5d).

`deviation_mm` is measured from the face's surface. A segment along a curved edge (a rim) can lie
farther from its curve than that, measured in the plane of a face that shares the edge: the planar
caps of the part corpus's steeper hourglass (case T3) are 16-gons in their r = 5 rims at h = 2 with
the default curve tolerance, 0.098 mm inside the circle in their plane, while the cones' deviation
is 0.056 mm. The new key holds the sag; `deviation_mm` keeps its meaning.

The tests need OPENPHYSICS_CAD_WORKER; without it they are skipped, not passed.
"""
import copy
import json
import math
import os
import shutil
from pathlib import Path

import numpy as np
import pytest

from simcase.studio import cad_mesh

FIXTURES = json.loads((Path(__file__).parent / "cad_part_cases.json").read_text())["fixtures"]


@pytest.fixture
def native():
    worker = os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")
    if not worker:
        pytest.skip("Pinned CAD worker required")


def plc_of(name, h, tol):
    prepared, refusal = cad_mesh.prepare(copy.deepcopy(FIXTURES[name]), h, tol)
    assert refusal is None, refusal
    return prepared["solid"]["plc"]


def rim_sag(plc, radius, height):
    """The largest chord sag of the PLC's facet sides with both ends on the circle of `radius` about
    the y axis at y = `height`, computed from the points alone."""
    p = np.array(plc["vertices_mm"])
    r, y = np.hypot(p[:, 0], p[:, 2]), p[:, 1]
    on = (np.abs(r - radius) < 1e-6) & (np.abs(y - height) < 1e-6)
    sag = 0.0
    for facet in plc["facets"]:
        for loop in facet:
            for a, b in zip(loop, loop[1:] + loop[:1]):
                if on[a] and on[b]:
                    c = np.linalg.norm(p[a] - p[b])
                    sag = max(sag, radius - math.sqrt(max(radius * radius - c * c / 4, 0.0)))
    return sag


@pytest.mark.parametrize("h,tol", [(2.0, None), (1.0, None), (2.0, 0.01)])
def test_the_cones_give_their_rims_sag(native, h, tol):
    plc = plc_of("b8_hourglass_steep", h, tol)
    cones = [c for c in plc["curved"] if c["surface"] == "cone"]
    assert len(cones) == 2
    # the profile's rims: r 5 at y 0 and 4 (the caps), r 2 at y 2 (the neck)
    want = max(rim_sag(plc, 5.0, 0.0), rim_sag(plc, 5.0, 4.0), rim_sag(plc, 2.0, 2.0))
    assert want > 0
    assert max(c["boundary_sag_mm"] for c in cones) == pytest.approx(want, rel=1e-9, abs=1e-12)


def test_the_cap_sag_exceeds_the_cone_deviation_at_h_2(native):
    plc = plc_of("b8_hourglass_steep", 2.0, None)
    for c in plc["curved"]:
        assert c["boundary_sag_mm"] > c["deviation_mm"], c


@pytest.mark.parametrize("name", ["b8_hourglass_steep", "b8_cup", "b8_kernel_shell", "plate_hole_fillet"])
@pytest.mark.parametrize("h,tol", [(2.0, None), (1.0, 0.01)])
def test_every_curved_entry_gives_its_sag_within_the_tolerance(native, name, h, tol):
    plc = plc_of(name, h, tol)
    limit = tol if tol is not None else min(0.1, h)
    assert plc["curved"]
    for c in plc["curved"]:
        assert 0.0 <= c["boundary_sag_mm"] <= limit * (1 + 1e-9), c
