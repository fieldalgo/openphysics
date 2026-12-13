# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A whole sphere, cut only along one seam from pole to pole, is sampled on its lattice (stage 5d2,
the part acceptance corpus's MQ9).

The stage 4 spherical shell (spheres of radius 5 and 10 about the origin, a revolved half annulus)
has two faces, each a whole sphere whose only edge is the revolve's seam, with both poles on it. The
sphere lattice (stage 5d) is laid out in the stereographic plane about one pole, which sends the
other pole to infinity, so these faces were sampled by projection: smallest angles 9.9 to 11.5
degrees, 2,400 and 1,008 triangles at h 2. Now each is split along the circle of latitude through
the seam's sample nearest the equator, sampled as a row of the sphere lattice (its radius's count
per turn, one point the seam sample), and each side is a cap about its own pole as the ball cup's
contact is: 1,340 and 604 triangles at h 2, smallest angles 25.0 and 25.1 degrees.

The tests need OPENPHYSICS_CAD_WORKER (the meshing test also the compiled mesher); without them they
are skipped, not passed.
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
#: the smallest angle of a triangle on a lattice (version 9 section 7)
MIN_ANGLE = 15.0
#: the deviation bound at the default tolerance (MQ9)
DEVIATION = 0.1
RADII = {"outer": 10.0, "inner": 5.0}
CENTRE = np.zeros(3)


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


def shell():
    cases = json.loads((Path(__file__).parent / "cad_part_cases.json").read_text())
    return copy.deepcopy(cases["fixtures"]["shell"])


@pytest.fixture
def worker():
    if not (os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")):
        pytest.skip("Pinned CAD worker required")


@pytest.fixture
def native(worker):
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Compiled mesher required")


def spheres(h):
    prepared, refusal = cad_mesh.prepare(shell(), h, None)
    assert refusal is None, refusal
    plc = prepared["solid"]["plc"]
    entries = {c["tag"].rsplit("/", 1)[-1]: c for c in plc["curved"]}
    assert sorted(entries) == sorted(RADII), entries
    return plc, entries


@pytest.mark.parametrize("h", [2.0, 1.0, 0.5])
def test_both_spheres_are_on_the_lattice(worker, h):
    _, entries = spheres(h)
    for name, entry in entries.items():
        assert (entry["surface"], entry["sampling"]) == ("sphere", "lattice"), entry
        assert entry["min_angle_deg"] >= MIN_ANGLE, (name, entry)
        assert entry["deviation_mm"] <= DEVIATION, (name, entry)


@pytest.mark.parametrize("h", [2.0, 1.0])
def test_each_sphere_is_closed_through_both_poles(worker, h):
    """Each sphere's triangles: every side shared by exactly two of them (the circle the caps meet
    along included), every vertex on the sphere, both poles among them."""
    plc, _ = spheres(h)
    points = np.array(plc["vertices_mm"])
    for name, radius in RADII.items():
        tris = [f[0] for f, t in zip(plc["facets"], plc["tags"]) if t.rsplit("/", 1)[-1] == name]
        sides = Counter(tuple(sorted((t[i], t[(i + 1) % 3]))) for t in tris for i in range(3))
        assert set(sides.values()) == {2}, name
        used = points[sorted({v for t in tris for v in t})]
        assert np.allclose(np.linalg.norm(used - CENTRE, axis=1), radius, atol=1e-9), name
        for pole in (CENTRE + [0, radius, 0], CENTRE - [0, radius, 0]):
            assert np.linalg.norm(used - pole, axis=1).min() < 1e-9, (name, pole)


@pytest.mark.parametrize("h", [2.0, 1.0])
def test_the_shell_meshes_above_the_k2_floor(native, h):
    cad_mesh._cache.clear()
    reply = cad_mesh.generate(shell(), h, None, jobs=Jobs())
    assert reply["ok"], reply
    mesh = cad_mesh.unpack_mesh(reply["volume_mesh"])
    p = mesh["nodes_m"][mesh["tetrahedra"]] * 1e3
    assert (np.linalg.det(p[:, 1:] - p[:, :1]) / 6 / h ** 3).min() >= K2_FLOOR


def test_both_spheres_are_on_the_lattice_at_the_fine_tolerance(worker):
    """At h 2 with curve_tolerance_mm 0.01 (step √(4 R tol)): deviations 0.010 and 0.0091 mm,
    smallest angles 24.6 and 24.8 degrees when measured."""
    prepared, refusal = cad_mesh.prepare(shell(), 2.0, 0.01)
    assert refusal is None, refusal
    for entry in prepared["solid"]["plc"]["curved"]:
        assert (entry["surface"], entry["sampling"]) == ("sphere", "lattice"), entry
        assert entry["min_angle_deg"] >= MIN_ANGLE, entry
        assert entry["deviation_mm"] <= 0.01, entry


def test_the_shell_meshes_above_the_k2_floor_at_the_fine_tolerance(native):
    """h 2, curve_tolerance_mm 0.01: smallest V / h³ 2.13e-4 when measured."""
    cad_mesh._cache.clear()
    reply = cad_mesh.generate(shell(), 2.0, 0.01, jobs=Jobs())
    assert reply["ok"], reply
    mesh = cad_mesh.unpack_mesh(reply["volume_mesh"])
    p = mesh["nodes_m"][mesh["tetrahedra"]] * 1e3
    assert (np.linalg.det(p[:, 1:] - p[:, :1]) / 6 / 2.0 ** 3).min() >= K2_FLOOR
