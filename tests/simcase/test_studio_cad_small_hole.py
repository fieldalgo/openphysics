# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A hole whose circumference is much shorter than the size is sampled with at least four points per
turn (cad_document_v9.md section 7).

The worker sampled a circle edge at the step, so a circle shorter than about twice the step got two
points per turn: a chord through the axis, whose midpoint has no point on the cylinder to project to,
and the hole's wall was refused as CAD_MESH_UNSUPPORTED surface. A hole of 0.2 mm in a 30 x 30 x 2 mm
plate (the first four commands of the part corpus's fixture b8_hole_patterns, case MP1) was refused at
h = 2, 1 and 0.5 mm, and so was the fixture with its 127 holes at h = 2 and 1 mm. A circle now has at
least four points per turn, and a cylinder's lattice rows as many.

The volume of each mesh lies between that of the exact solid and that of the plate with half of each
hole's volume removed: an inscribed polygon of at least four points per turn on each rim keeps more
than half of the circle's area (a square keeps 2 / pi).

The tests need OPENPHYSICS_CAD_WORKER and the compiled mesher; without them they are skipped, not
passed.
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

#: the sliver floor of case K2 (tests/simcase/cad_part_cases.json)
K2_FLOOR = 1e-6
FIXTURE = json.loads((Path(__file__).parent / "cad_part_cases.json").read_text())["fixtures"]["b8_hole_patterns"]
#: the plate: 30 x 30 x 2 mm
PLATE_MM3 = 30 * 30 * 2.0
#: the distinct holes of b8_hole_patterns (the second pair of patterns puts its copies on the first's)
PATTERN_HOLES = 127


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


def one_hole(diameter):
    doc = copy.deepcopy(FIXTURE)
    doc["commands"] = doc["commands"][:4]
    assert doc["commands"][3]["op"] == "hole"
    doc["commands"][3]["diameter"] = diameter
    doc["conditions"] = []
    return doc


def meshed(doc, h):
    cad_mesh._cache.clear()
    reply = cad_mesh.generate(doc, h, None, jobs=Jobs())
    assert reply["ok"], reply
    mesh = cad_mesh.unpack_mesh(reply["volume_mesh"])
    p = mesh["nodes_m"][mesh["tetrahedra"]] * 1e3
    v = np.linalg.det(p[:, 1:] - p[:, :1]) / 6
    assert (v / h ** 3).min() >= K2_FLOOR, (v / h ** 3).min()
    return float(v.sum())


def test_the_fixture_starts_with_a_plate_and_one_hole():
    commands = FIXTURE["commands"]
    assert [c["op"] for c in commands[:4]] == ["sketch", "extrude", "sketch", "hole"]
    assert commands[1]["depth"] == 2 and commands[3]["diameter"] == 0.2 and commands[3]["depth"] == "through"


@pytest.mark.parametrize("h", [2.0, 1.0, 0.5])
@pytest.mark.parametrize("diameter", [0.2, 0.5])
def test_a_small_hole_meshes(native, diameter, h):
    hole = math.pi * diameter ** 2 / 4 * 2
    volume = meshed(one_hole(diameter), h)
    assert PLATE_MM3 - hole <= volume <= PLATE_MM3 - hole / 2, (volume, PLATE_MM3 - hole)


@pytest.mark.parametrize("h", [2.0, 1.0])
def test_the_hole_patterns_mesh(native, h):
    hole = math.pi * 0.2 ** 2 / 4 * 2
    volume = meshed(copy.deepcopy(FIXTURE), h)
    assert PLATE_MM3 - PATTERN_HOLES * hole <= volume <= PLATE_MM3 - PATTERN_HOLES * hole / 2, volume
