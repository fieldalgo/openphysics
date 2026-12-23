# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A thin wall is locked only when it is also thin against its faces' boundary samples.

The worker samples the planar faces of a wall thinner than the size / THIN_SIZE into locked
triangles on the lattice of their planes (cad_document_v9.md section 7, test_studio_cad_thin_lock.py).
At the size of a whole part (h = its diagonal / 20, as the public STEP baseline meshes) that reach
covers most walls of a machined part, whose outlines are curved edges sampled at the curve tolerance:
locked triangles at the size meet those samples at a few degrees, and the mesher failed on 11 of the
public STEP corpus's files. The wall is now locked only when it is also thinner than half the median
segment of its faces' outlines (THIN_SPACING in tools/studio_cad/sample.rs); K3's shell (t = 0.2 mm,
outline segments 0.83 mm at h = 1 mm) stays locked.

A disc of radius 10 mm at h = 5 mm: its circle is sampled about 2.8 mm apart, so a 2 mm thick disc is
no longer a locked wall, and a 1 mm one still is.

The tests need the CAD worker and the compiled mesher; without them they are skipped, not passed.
"""
import math

import cad_worker
import numpy as np
import pytest
from simcase.studio import cad_mesh


def disc(r, t):
    sketch = {"op": "sketch", "id": "s1", "plane": "XY", "points": [{"id": "c", "xy": [0.01, 0]}], "lines": [], "arcs": [],
              "circles": [{"id": "rim", "center": "c", "r": r * 0.97}],
              "constraints": [{"id": "cx", "kind": "coordinate", "point": "c", "axis": "x", "value": 0},
                              {"id": "cy", "kind": "coordinate", "point": "c", "axis": "y", "value": 0},
                              {"id": "d", "kind": "diameter", "curve": "rim", "value": 2 * r}]}
    extrude = {"op": "extrude", "id": "e2", "sketch": "s1", "body": "body3", "operation": "new", "depth": t, "flip": False}
    return {"format": "openphysics-cad", "version": 5, "name": "disc", "unit": "mm", "next_id": 100, "workplanes": [],
            "commands": [sketch, extrude], "conditions": []}


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture
def native():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def plane_lattice(doc, h):
    prepared, refusal = cad_mesh.prepare(doc, h, None)
    assert refusal is None, refusal
    return [c for c in prepared["solid"]["plc"].get("curved", []) if c.get("surface") == "plane"]


def test_a_disc_thick_against_its_outline_samples_is_not_locked(native):
    """t = 2 mm is below h / THIN_SIZE (3.97 mm) but above half the circle's sample spacing: the two
    planar faces stay polygon facets, and the disc meshes with its exact volume."""
    assert plane_lattice(disc(10, 2), 5.0) == []
    cad_mesh._cache.clear()
    reply = cad_mesh.generate(disc(10, 2), 5.0, None, jobs=Jobs())
    assert reply["ok"], reply
    m = cad_mesh.unpack_mesh(reply["volume_mesh"])
    p = m["nodes_m"][m["tetrahedra"]] * 1e3
    volume = float(np.sum(np.linalg.det(p[:, 1:] - p[:, :1]) / 6))
    # the curved side is a chord polygon: short of the disc by at most (2/3) sagitta × perimeter ×
    # thickness, the sagitta at most the 0.1 mm curve tolerance (the route's own volume check passed)
    exact = math.pi * 10 ** 2 * 2
    assert 0 <= exact - volume <= 2 / 3 * 0.1 * 2 * math.pi * 10 * 2, (volume, exact)


def test_a_disc_thin_against_its_outline_samples_is_locked(native):
    """t = 1 mm is below half the circle's sample spacing: both planar faces are on the lattice."""
    assert len(plane_lattice(disc(10, 1), 5.0)) == 2
