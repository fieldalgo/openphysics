# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A thin wall's planar faces are laid at half the size where four times its thickness is less than half the size
(cad_document_v9.md section 7, stage 12).

At the size, a locked wall of thickness t is one tetrahedron thick and its tetrahedra are about h / t times as wide
as they are thick: on the public NIST CTC-03 at h 29.745 mm (plates 1 to 3 mm thick), 7,374 of 122,906 tetrahedra
had a mean ratio 12 (3V)^(2/3) / sum(l^2) under 0.05. Half the size, not a step of a few thicknesses, keeps a very
thin wall from a lattice as fine as its thickness, so that a plate's tetrahedra grow at most about four times. A
wall at least h / 8 thick (case K3, t 0.2 at h 1) is laid at the size as before (test_studio_cad_thin_lock.py).

The parts: plates 200 x 100 x t at h 11.18 mm (t 1, 0.5, 0.2 and 0.1 mm) and the corpus's shell b8_thin_shell at h 5
and 2 mm. Each count is held under four times the count at the size, measured on the worker before (the
criterion set before the floor was measured), and the elements with a mean ratio under 0.05 at no more than
before. The volume is the exact one. The tests need the CAD worker and the compiled mesher; without them they are
skipped, not passed.
"""
import copy
import json
import math
from pathlib import Path

import numpy as np
import pytest
import cad_worker

from simcase.studio import cad_mesh, cad_replay

CASES = json.loads((Path(__file__).parent / "cad_part_cases.json").read_text())
#: at most this many times the tetrahedra at the size (the criterion set before the floor was measured)
GROWTH = 4


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture
def native():
    worker = cad_worker.worker_path()
    if not worker or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def plate(t, lx=200.0, ly=100.0, workplane=None):
    pts = [(0.0, 0.0), (lx, 0.0), (lx, ly), (0.0, ly)]
    ids = [f"p{i}" for i in range(len(pts))]
    cons = []
    for i, (x, y) in enumerate(pts):
        cons += [{"id": f"cx{i}", "kind": "coordinate", "point": ids[i], "axis": "x", "value": x},
                 {"id": f"cy{i}", "kind": "coordinate", "point": ids[i], "axis": "y", "value": y}]
    sketch = {"op": "sketch", "id": "sketch1", "plane": "wp9" if workplane else "XY", "points": [{"id": ids[i], "xy": [x, y]} for i, (x, y) in enumerate(pts)],
              "lines": [{"id": f"l{i}", "start": ids[i], "end": ids[(i + 1) % len(pts)]} for i in range(len(pts))],
              "arcs": [], "circles": [], "constraints": cons}
    upgraded = cad_replay.upgrade({"format": "openphysics-cad", "version": 9, "name": "Plate", "unit": "mm", "next_id": 10,
                                   "files": [], "workplanes": [dict(id="wp9", **workplane)] if workplane else [],
                                   "commands": [sketch, {"op": "extrude", "id": "extrude2", "sketch": "sketch1", "body": "body3",
                                                         "operation": "new", "depth": t, "flip": False}],
                                   "materials": [], "bodies": [], "interfaces": [], "conditions": []})
    assert upgraded["ok"], upgraded
    return upgraded["document"], lx * ly * t


def shell():
    doc = copy.deepcopy(CASES["fixtures"]["b8_thin_shell"])
    t = doc["commands"][2]["thickness"]
    return doc, 20 * 10 * 5 - (20 - 2 * t) * (10 - 2 * t) * (5 - t)


def mesh(doc, h):
    """The mesh's tetrahedra: their volumes (mm^3) and mean ratios, and the longest side of a locked triangle."""
    cad_mesh._cache.clear()
    prepared, refusal = cad_mesh.prepare(copy.deepcopy(doc), h, None)
    assert refusal is None, refusal
    plc = prepared["solid"]["plc"]
    points = np.asarray(plc["vertices_mm"])
    locked = [plc["facets"][i][0] for i in plc["locked"]]
    side = max(np.linalg.norm(points[f[(k + 1) % 3]] - points[f[k]]) for f in locked for k in range(3))
    reply = cad_mesh.generate(doc, h, None, jobs=Jobs())
    assert reply["ok"], reply
    m = cad_mesh.unpack_mesh(reply["volume_mesh"])
    p = m["nodes_m"][m["tetrahedra"]] * 1e3
    volume = np.linalg.det(p[:, 1:] - p[:, :1]) / 6
    l2 = sum(np.sum((p[:, a] - p[:, b]) ** 2, axis=1) for a in range(4) for b in range(a + 1, 4))
    return volume, 12 * (3 * np.abs(volume)) ** (2 / 3) / l2, side


# part, h, (tetrahedra, under 0.05) at the size on the worker before (cad12 thin-wall study, worker cache off)
FLOORED = [
    ("plate", 1.0, 11.18, (1907, 0)),
    ("plate", 0.5, 11.18, (2479, 23)),
    ("plate", 0.2, 11.18, (1737, 1)),
    ("plate", 0.1, 11.18, (2476, 18)),
    ("shell", None, 5.0, (722, 2)),
    ("shell", None, 2.0, (2514, 2)),
]


@pytest.mark.parametrize("part,t,h,before", FLOORED)
def test_a_thin_wall_is_laid_finer_than_the_size_but_grows_under_four_times(native, part, t, h, before):
    """Measured: the plates 4,697, 4,727, 4,769 and 4,799 tetrahedra (2.5, 1.9, 2.7 and 1.9 times), 0, 0, 0 and 8 under
    0.05; the shell 1,584 at h 5 (2.2 times, 1 under 0.05) and 4,117 at h 2 (1.6 times, 2). Every locked triangle's
    side is under the size and at least a quarter of it (the floor's half size, less the lattice's rows fitted to the
    face)."""
    doc, exact = plate(t) if part == "plate" else shell()
    volume, quality, side = mesh(doc, h)
    count, poor = before
    assert len(volume) <= GROWTH * count, (len(volume), count)
    assert int((quality < 0.05).sum()) <= poor, (int((quality < 0.05).sum()), poor)
    assert h / 4 <= side < h, (side, h)
    assert volume.min() > 0
    assert abs(volume.sum() - exact) <= 1e-9 * exact, (volume.sum(), exact)


def locked_side(doc, h):
    """The longest side of a locked triangle of ``doc``'s surfaces at ``h``."""
    cad_mesh._cache.clear()
    prepared, refusal = cad_mesh.prepare(copy.deepcopy(doc), h, None)
    assert refusal is None, refusal
    plc = prepared["solid"]["plc"]
    points = np.asarray(plc["vertices_mm"])
    locked = [plc["facets"][i][0] for i in plc["locked"]]
    assert locked
    return max(np.linalg.norm(points[f[(k + 1) % 3]] - points[f[k]]) for f in locked for k in range(3))


C, S = math.cos(0.7), math.sin(0.7)
PLACES = {"on XY": None, "moved": {"origin": [13.7, -4.1, 2.9], "x_axis": [1, 0, 0], "normal": [0, 0, 1]},
          "moved and turned": {"origin": [13.7, -4.1, 2.9], "x_axis": [C, S, 0], "normal": [-0.6 * S, 0.6 * C, 0.8]}}


@pytest.mark.parametrize("place", PLACES)
def test_a_wall_of_an_eighth_of_the_size_is_laid_at_the_size_wherever_it_lies(native, place):
    """h = 8 t (0.1 mm at 0.8 mm) is a tie: four thicknesses are half the size. Whichever way the rounding of the
    measured gap falls, moved or turned, the plate is laid at the size as before (measured: longest locked side 0.8 in
    all three places; without the tie's share, 0.49 on XY and turned, 0.8 moved). A plate 1 % thinner is laid finer
    in all three (0.49 to 0.61)."""
    h = 0.8
    assert locked_side(plate(0.1, 8.0, 6.0, PLACES[place])[0], h) >= 0.99 * h
    assert locked_side(plate(0.099, 8.0, 6.0, PLACES[place])[0], h) < 0.99 * h


@pytest.mark.parametrize("t,floored", [(0.2, True), (1.0, False)])
def test_a_thin_wall_s_face_with_a_size_of_its_own_takes_the_floor_of_that_size(native, t, floored):
    """The upper face of a plate has a mesh size of 4 mm at h 11.18 mm (cad_document_v16.md section 23). The floor is taken
    of the face's own size: four times 0.2 mm is less than half of 4 mm, so that face is laid at 2 mm; four times 1 mm is
    not, so it is laid at 4 mm, although it is under half the run's size. The face below keeps the run's floor of 5.59 mm,
    halved where the size growing from the face above asks for less."""
    size, h = 4.0, 11.18
    doc, _ = plate(t)
    upper, lower = "body3/extrude2/sketch1/end", "body3/extrude2/sketch1/start"
    doc["conditions"] = [{"id": "mesh_size90", "kind": "mesh_size", "size": size, "faces": [upper], "unresolved": []}]
    prepared, refusal = cad_mesh.prepare(copy.deepcopy(doc), h, None)
    assert refusal is None, refusal
    plc = prepared["solid"]["plc"]
    points, locked = np.asarray(plc["vertices_mm"]), set(plc["locked"])
    inside = {}
    for i, (facet, tag) in enumerate(zip(plc["facets"], plc["tags"])):
        if i in locked and tag in (upper, lower):
            corners = points[facet[0]]
            # away from the rim, whose samples the two faces' rows meet
            if corners[:, 0].min() > 15 and corners[:, 0].max() < 185 and corners[:, 1].min() > 15 and corners[:, 1].max() < 85:
                inside.setdefault(tag, []).append(max(np.linalg.norm(corners - np.roll(corners, 1, axis=0), axis=1)))
    assert len(inside[upper]) > 100 and len(inside[lower]) > 20
    step = size / 2 if floored else size
    assert 0.9 * step < min(inside[upper]) and max(inside[upper]) <= step * (1 + 1e-9), (min(inside[upper]), max(inside[upper]))
    assert 0.9 * h / 4 < min(inside[lower]) and max(inside[lower]) <= h / 2 * (1 + 1e-9), (min(inside[lower]), max(inside[lower]))
