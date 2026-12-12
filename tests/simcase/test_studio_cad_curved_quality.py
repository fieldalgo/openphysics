# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Mesh quality of models with curved faces on the pinned worker (cad_document_v6.md section 8).

Each model is meshed through the mesh route at h 2 and 1 mm, without a curve tolerance and with 0.01
mm. A mesh is accepted only if every tetrahedron's exact orientation is positive and its smallest
V / h_loc^3 is at least 1e-12 (reason sliver): so an accepted mesh here is also checked to that
floor. The ball in its cup at curve tolerance 0.01 still samples its spherical contact with slivers
(version 6 sampling of a sphere: a grid of rows and meridians whose quads are flat isosceles
trapezoids); it is expected to be refused as a sliver, before any solve, with its ratio below the
floor. The cone in its seat was refused the same way until cones were sampled on the lattice
(cad_document_v8.md section 7); it now meshes and is held to the same floor as the other models. On a worker before the sampling fix
(track B, e59116d and earlier) the cylinder and the shaft at h 2 and 0.01 were refused here as
slivers (8.8e-18 and 8.3e-18), so this test fails there. It needs OPENPHYSICS_CAD_WORKER, the
compiled mesher and a worker that samples curved faces; without them it is skipped, not passed.
"""
import copy
import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent / "lib"))
from cad_curved_models import ball_cup, cone_seat, shaft_in_hole  # noqa: E402

from simcase.studio import cad_mesh  # noqa: E402
from test_studio_cad_heat import corpus_fixture  # noqa: E402

MODELS = {"cylinder": lambda: corpus_fixture("cylinder"), "shaft in hole": shaft_in_hole,
          "ball cup": ball_cup, "cone seat": cone_seat}
#: models whose curved contact is still sampled with slivers at curve tolerance 0.01 (spheres keep the
#: version 6 sampling; cones are on the lattice from version 8). None since a flat quad of a contact
#: area that cannot be fanned is split on its longest side: the ball cup at 0.01 meshes above
#: Studio's floor (1e-12), though below the corpus's K2 floor (1e-6) at h 2 and 1.
SLIVERED = set()
#: the sliver floor of case K2 (tests/simcase/cad_part_cases.json)
K2_FLOOR = 1e-6


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture
def native():
    # the worker as cad_replay finds it: OPENPHYSICS_CAD_WORKER, else openphysics-cad-worker on PATH
    worker = os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")
    if not worker or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


@pytest.mark.parametrize("tol", [None, 0.01])
@pytest.mark.parametrize("h", [2.0, 1.0])
@pytest.mark.parametrize("model", list(MODELS))
def test_curved_meshes_have_no_slivers(native, model, h, tol):
    cad_mesh._cache.clear()
    reply = cad_mesh.generate(copy.deepcopy(MODELS[model]()), h, tol, jobs=Jobs())
    if reply.get("code") == "CAD_MESH_UNSUPPORTED" and reply["params"]["reason"] == "surface":
        pytest.skip("this worker does not sample curved faces yet (B4-3)")
    if (model, tol) in SLIVERED:
        assert (reply["ok"], reply["code"], reply["params"]["reason"]) == (False, "CAD_MESH_QUALITY", "sliver"), reply
        # below the floor; not necessarily > 0 in floating point: an exactly positive tetrahedron (the
        # orientation check is exact) can have a float volume that rounds to 0 or below
        assert reply["params"]["min_ratio"] < cad_mesh.SLIVER_RATIO
        return
    assert reply["ok"], reply
    mesh = cad_mesh.unpack_mesh(reply["volume_mesh"])
    p = mesh["nodes_m"][mesh["tetrahedra"]] * 1e3
    # an independent recount of the floor with the global size (h_loc <= h, so V / h^3 <= V / h_loc^3
    # is the stricter ratio here: no mesh_size condition makes h_loc smaller than h)
    assert (np.linalg.det(p[:, 1:] - p[:, :1]) / 6 / h ** 3).min() >= cad_mesh.SLIVER_RATIO


@pytest.mark.parametrize("h", [2.0, 1.0, 0.5])
def test_the_ball_cup_meshes_above_the_k2_floor_with_the_default_tolerance(native, h):
    """The ball in its cup with the default curve tolerance (0.1 mm): its contact area's flat quads
    whose fan is too thin were left flat and refused as sliver at h 1 and 0.5 (V / h^3 2.4e-17)."""
    cad_mesh._cache.clear()
    reply = cad_mesh.generate(copy.deepcopy(ball_cup()), h, None, jobs=Jobs())
    assert reply["ok"], reply
    mesh = cad_mesh.unpack_mesh(reply["volume_mesh"])
    p = mesh["nodes_m"][mesh["tetrahedra"]] * 1e3
    assert (np.linalg.det(p[:, 1:] - p[:, :1]) / 6 / h ** 3).min() >= K2_FLOOR
