# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A straight edge of a lattice face that ends beside a much shorter edge is sampled finer near that
end (stage 5d2).

The corpus's drafted box (b8_box_10_draft44: a 10 mm square extruded 5 mm and drafted 44 degrees)
has a top face 0.343 mm square, so each tilted side is a trapezoid whose top edge is 0.343 mm long
beside slant edges about 8.5 mm long. Sampled at the full step (h √3/2, 1.73 mm at h 2), the planar
lattice joined the short top edge to the first sample down each slant edge, with no lattice point
between them (the lattice keeps 0.4 of a step from the boundary), and the sides' smallest angles at
h 2 were 9.95 to 14.07 degrees. A straight edge's spacing now starts, at an end where another edge
shorter than half the spacing ends, at that edge's length and grows by half the distance along, up
to the spacing. Across the part corpus at h 2 and 1 this changes the samples of the drafted box and
one edge of the kernel shell (its chamfer face's smallest angle goes from 29.5 to 23.9 degrees);
the other 207 PLCs are unchanged.

The tests need OPENPHYSICS_CAD_WORKER (the last also the compiled mesher); without them they are
skipped, not passed.
"""
import copy
import json
import os
import shutil
from pathlib import Path

import numpy as np
import pytest

from simcase.studio import cad_mesh

#: the sliver floor of case K2 (tests/simcase/cad_part_cases.json)
K2_FLOOR = 1e-6
#: the smallest angle of a triangle on a lattice (version 9 section 7)
MIN_ANGLE = 15.0
SIDES = ("bottom", "right", "top", "left")
DEPTH = 5.0
INSET = DEPTH * np.tan(np.radians(44.0))


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


def drafted_box():
    cases = json.loads((Path(__file__).parent / "cad_part_cases.json").read_text())
    return copy.deepcopy(cases["fixtures"]["b8_box_10_draft44"])


@pytest.fixture
def worker():
    if not (os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")):
        pytest.skip("Pinned CAD worker required")


@pytest.fixture
def native(worker):
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Compiled mesher required")


@pytest.mark.parametrize("h", [2.0, 1.0, 0.5])
def test_the_drafted_sides_are_on_the_plane_lattice_above_fifteen_degrees(worker, h):
    prepared, refusal = cad_mesh.prepare(drafted_box(), h, None)
    assert refusal is None, refusal
    sides = {c["tag"].rsplit("/", 1)[-1]: c for c in prepared["solid"]["plc"]["curved"]}
    assert sorted(sides) == sorted(SIDES), sides
    for name, entry in sides.items():
        assert (entry["surface"], entry["sampling"]) == ("plane", "lattice"), entry
        assert entry["min_angle_deg"] >= MIN_ANGLE, (name, entry)


@pytest.mark.parametrize("h", [2.0, 1.0])
def test_a_slant_edge_grows_from_the_short_edge(worker, h):
    """The samples on the slant edge from the top face's corner down to the base's corner: the first
    step from the top is the top edge's length within the rounding up of the count, each step at
    most e^0.5 (1.65) times the one before (a spacing that grows by half the distance along grows by
    that factor per step), and none longer than h √3/2."""
    prepared, refusal = cad_mesh.prepare(drafted_box(), h, None)
    assert refusal is None, refusal
    points = np.array(prepared["solid"]["plc"]["vertices_mm"])
    top = np.array([INSET, INSET, DEPTH])
    base = np.array([0.0, 0.0, 0.0])
    along = (top - base) / np.linalg.norm(top - base)
    off = points - base
    t = off @ along
    on = np.linalg.norm(off - np.outer(t, along), axis=1) < 1e-6
    t = np.sort(t[on & (t > -1e-9) & (t < np.linalg.norm(top - base) + 1e-9)])
    steps = np.diff(t)[::-1]  # from the top down
    short = 10.0 - 2 * INSET
    spacing = h * np.sqrt(3) / 2
    assert len(steps) > 1
    assert short * (1 - 1e-9) <= steps[0] <= 1.5 * short, steps
    assert (steps[1:] <= np.exp(0.5) * steps[:-1] * (1 + 1e-9)).all(), steps
    assert steps.max() <= spacing * (1 + 1e-9), steps


@pytest.mark.parametrize("h", [2.0, 1.0])
def test_the_drafted_box_meshes_above_the_k2_floor(native, h):
    cad_mesh._cache.clear()
    reply = cad_mesh.generate(drafted_box(), h, None, jobs=Jobs())
    assert reply["ok"], reply
    mesh = cad_mesh.unpack_mesh(reply["volume_mesh"])
    p = mesh["nodes_m"][mesh["tetrahedra"]] * 1e3
    assert (np.linalg.det(p[:, 1:] - p[:, :1]) / 6 / h ** 3).min() >= K2_FLOOR
