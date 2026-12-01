# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Thin strips across facets are refused before boundary recovery when the points they need
exceed the point cap; ordinary inputs are not."""

import time

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if meshloom._kernel is None:
    pytest.skip("meshloom kernel not built", allow_module_level=True)

from meshloom import RefineError  # noqa: E402


def _cylinder(k, radius=0.4, z1=0.3):
    """A closed cylinder of k thin side rectangles (two triangles each) and fan caps."""
    t = 2.0 * np.pi * np.arange(k) / k
    ring = np.stack([radius * np.cos(t), radius * np.sin(t)], axis=1)
    pts = np.concatenate([np.column_stack([ring, np.zeros(k)]), np.column_stack([ring, np.full(k, z1)]),
                          [[0.0, 0.0, 0.0], [0.0, 0.0, z1]]])
    i = np.arange(k)
    j = (i + 1) % k
    cb, ct = 2 * k, 2 * k + 1
    tris = np.concatenate([np.stack([np.full(k, cb), j, i], axis=1), np.stack([np.full(k, ct), i + k, j + k], axis=1),
                           np.stack([i, j, j + k], axis=1), np.stack([i, j + k, i + k], axis=1)])
    return pts, [[list(map(int, tri))] for tri in tris]


def test_thin_side_strips_over_the_cap_are_refused_at_once():
    pts, facets = _cylinder(2000)
    t0 = time.perf_counter()
    with pytest.raises(RefineError, match=r"^thin strips: input edges .* more than the cap of 20000 \(max_points\)"):
        meshloom.generate3d(pts, facets, h=0.1, domain="parity", max_points=20000)
    assert time.perf_counter() - t0 < 30.0


def test_thin_strips_under_the_cap_and_ordinary_surfaces_mesh():
    pts, facets = _cylinder(48)
    m = meshloom.generate3d(pts, facets, h=0.1, domain="parity")
    assert len(m["tetrahedra"]) > 0
