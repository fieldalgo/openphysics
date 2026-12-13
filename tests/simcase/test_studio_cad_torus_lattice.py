# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A face of a torus is sampled on its lattice (stage 5d2; the part acceptance corpus's MQ2 and
MQ3).

Rows on circles about the axis, equally spaced along the meridian at step √3/2 (the step that of
the torus's least radius of curvature, min(h, √(8 min(r, R - r) tol))), each with cone_count of its
own radius points per turn and a cone row's phase rule, triangulated in the conformal plane
(t, u), u = ∫ ds / ρ: there the metric is ρ² (dt² + du²), so a triangle has the torus's angles. A
rim about the axis is sampled with a row's count of its radius, a seam or a closed circle of the
tube at the rows' spacing.

By projection a ring groove (data/torus_groove.json, MQ2's model: a cylinder r 5 with a groove of
radius 2 about (5, 5)) had smallest angles of 15.64, 11.47 and 10.98 degrees at h 2, 1 and 0.5, and
SW2's swept band (c9_sweep_arc) 17.37, 17.47 and 16.92; on the lattice 26.05, 27.39, 26.86 and 27.3,
28.7, 26.1. A sweep whose side runs along lines and an arc (c9_sweep_bend, c9_sweep_hook) has its
torus face on the lattice and its tube faces as before.

The tests need OPENPHYSICS_CAD_WORKER (the meshing tests also the compiled mesher); without them
they are skipped, not passed.
"""
import copy
import json
import os
import shutil
from pathlib import Path

import numpy as np
import pytest

from simcase.studio import cad_mesh

HERE = Path(__file__).parent
#: the sliver floor of case K2 (tests/simcase/cad_part_cases.json)
K2_FLOOR = 1e-6
#: the smallest angle of a triangle on a lattice (version 9 section 7)
MIN_ANGLE = 15.0
CORPUS = json.loads((HERE / "cad_part_cases.json").read_text())["fixtures"]
MODELS = {"groove": (lambda: json.loads((HERE / "data" / "torus_groove.json").read_text()), "groove"),
          "band": (lambda: copy.deepcopy(CORPUS["c9_sweep_arc"]), "rim")}


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture
def worker():
    if not (os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")):
        pytest.skip("Pinned CAD worker required")


@pytest.fixture
def native(worker):
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Compiled mesher required")


def torus_entry(model, h, tol):
    make, face = MODELS[model]
    prepared, refusal = cad_mesh.prepare(make(), h, tol)
    assert refusal is None, refusal
    entries = [c for c in prepared["solid"]["plc"]["curved"] if c["tag"].endswith("/" + face)]
    assert len(entries) == 1, entries
    return entries[0]


@pytest.mark.parametrize("model", list(MODELS))
@pytest.mark.parametrize("h,tol,limit", [(2.0, None, 0.1), (1.0, None, 0.1), (0.5, None, 0.1), (2.0, 0.01, 0.01)])
def test_the_torus_face_is_on_its_lattice(worker, model, h, tol, limit):
    entry = torus_entry(model, h, tol)
    assert (entry["surface"], entry["sampling"]) == ("torus", "lattice"), entry
    assert entry["min_angle_deg"] >= MIN_ANGLE, entry
    assert entry["deviation_mm"] <= limit, entry


@pytest.mark.parametrize("model", list(MODELS))
@pytest.mark.parametrize("h,tol", [(2.0, None), (1.0, None), (2.0, 0.01)])
def test_it_meshes_above_the_k2_floor(native, model, h, tol):
    cad_mesh._cache.clear()
    reply = cad_mesh.generate(MODELS[model][0](), h, tol, jobs=Jobs())
    assert reply["ok"], reply
    mesh = cad_mesh.unpack_mesh(reply["volume_mesh"])
    p = mesh["nodes_m"][mesh["tetrahedra"]] * 1e3
    assert (np.linalg.det(p[:, 1:] - p[:, :1]) / 6 / h ** 3).min() >= K2_FLOOR


@pytest.mark.parametrize("name", ["c9_sweep_bend", "c9_sweep_hook"])
@pytest.mark.parametrize("h", [2.0, 1.0])
def test_a_sweep_along_lines_and_an_arc_meshes(native, name, h):
    """The side's torus face on the lattice, its tube faces as before; the mesh passes cad_mesh's
    volume check, whose bound counts every face the side's tag covers."""
    prepared, refusal = cad_mesh.prepare(copy.deepcopy(CORPUS[name]), h, None)
    assert refusal is None, refusal
    (entry,) = [c for c in prepared["solid"]["plc"]["curved"] if c["surface"] == "torus"]
    assert entry["sampling"] == "lattice", entry
    cad_mesh._cache.clear()
    reply = cad_mesh.generate(copy.deepcopy(CORPUS[name]), h, None, jobs=Jobs())
    assert reply["ok"], reply
