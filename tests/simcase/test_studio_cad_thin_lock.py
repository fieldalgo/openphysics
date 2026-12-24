# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The planar faces of a thin wall are sampled into locked triangles (cad_document_v9.md section 7).

Left to the mesher, a wall thinner than about the size is refined until its cells are about as large
as its thickness: a facet that the opposite wall encroaches is split. The box of case S1 shelled to
t = 0.2 mm (case K3, the part corpus's fixture b8_thin_shell) had 38,286 tetrahedra at h = 1 mm.
K3's bound is 5,484 (1.5 times an independent Gmsh mesh of 3,656). The worker now finds two planar
faces of one body that face each other less than the size / THIN_SIZE apart, and samples them into
locked triangles on the lattice of their planes. The mesher adds no point to them and fills the wall
with tetrahedra across its thickness.

The estimate before meshing follows: a locked wall adds no refinement excess, and each of its locked
triangles counts cad_mesh.LOCKED_THIN_TETRAHEDRA tetrahedra.

The tests need the CAD worker and the compiled mesher; without them they are skipped, not
passed.
"""
import copy
import json
from pathlib import Path

import numpy as np
import pytest
import cad_worker


from simcase.studio import cad_mesh

#: the sliver floor of case K2 and the bound of case K3 (tests/simcase/cad_part_cases.json)
K2_FLOOR = 1e-6
K3_BOUND = 5484
CASES = json.loads((Path(__file__).parent / "cad_part_cases.json").read_text())


def shell(t):
    doc = copy.deepcopy(CASES["fixtures"]["b8_thin_shell"])
    doc["commands"][2]["thickness"] = t
    return doc


def wall_volume(t):
    return 20 * 10 * 5 - (20 - 2 * t) * (10 - 2 * t) * (5 - t)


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


def mesh(doc, h):
    cad_mesh._cache.clear()
    reply = cad_mesh.generate(doc, h, None, jobs=Jobs())
    assert reply["ok"], reply
    m = cad_mesh.unpack_mesh(reply["volume_mesh"])
    p = m["nodes_m"][m["tetrahedra"]] * 1e3
    return np.linalg.det(p[:, 1:] - p[:, :1]) / 6


def test_case_k3_meshes_within_its_bound(native):
    v = mesh(shell(0.2), 1.0)
    assert len(v) <= K3_BOUND, len(v)
    assert v.min() / 1.0 ** 3 >= K2_FLOOR, v.min()
    assert abs(v.sum() - wall_volume(0.2)) <= 1e-9 * wall_volume(0.2)


@pytest.mark.parametrize("t,h", [(0.1, 1.0), (0.4, 1.0), (0.1, 2.0), (0.7, 2.0)])
def test_thin_shells_mesh_across_their_thickness(native, t, h):
    """The count is that of the locked surface (measured 1.6 to 3.1 tetrahedra per locked
    triangle), not of cells as thin as the wall: at most three times the K3 bound at h = 1 and one
    K3 bound at h = 2, where the unlocked mesh had 9,182 to 152,195."""
    v = mesh(shell(t), h)
    assert len(v) <= (3 if h == 1.0 else 1) * K3_BOUND, len(v)
    assert v.min() / h ** 3 >= K2_FLOOR, v.min()
    assert abs(v.sum() - wall_volume(t)) <= 1e-9 * wall_volume(t)


@pytest.mark.parametrize("t,h", [(0.2, 1.0), (0.1, 2.0)])
def test_the_estimate_counts_the_locked_wall(native, t, h):
    """Within a factor 1 to 2.5 of the mesh (measured 1.0 to 2.5), where it counted the refined wall
    before (38,127 and 154,970)."""
    doc = shell(t)
    prepared, refusal = cad_mesh.prepare(copy.deepcopy(doc), h, None)
    assert refusal is None, refusal
    plc = cad_mesh.Plc(prepared["solid"])
    assert plc.locked
    estimate = cad_mesh.estimate_tetrahedra(plc, cad_mesh.SizeField(doc, plc, h))
    count = len(mesh(doc, h))
    assert count <= estimate <= 2.5 * count, (estimate, count)


@pytest.mark.parametrize("t,h", [(0.2, 1.0), (0.1, 2.0)])
def test_the_estimate_adds_the_edges_between_thin_flat_walls(native, monkeypatch, t, h):
    """One tetrahedron for each wall thickness along the edges where two flat walls meet (cad_document_v16.md section 21.3):
    outside the bottom's 60 mm and four corners of 5 mm, inside the same less the walls. A plate has none."""
    def count(doc):
        prepared, refusal = cad_mesh.prepare(copy.deepcopy(doc), h, None)
        assert refusal is None, refusal
        plc = cad_mesh.Plc(prepared["solid"])
        return cad_mesh.estimate_tetrahedra(plc, cad_mesh.SizeField(prepared["doc"], plc, h))
    whole = count(shell(t))
    monkeypatch.setattr(cad_mesh, "THIN_CREASE_TETRAHEDRA", 0.0)
    edges = 60 + 4 * 5 + 2 * (20 - 2 * t + 10 - 2 * t) + 4 * (5 - t)
    assert whole - count(shell(t)) == pytest.approx(edges / t, rel=1e-6)


@pytest.mark.parametrize("t,h,fine", [(0.1, 2.0, True), (0.1, 1.0, True), (0.2, 1.0, False), (0.25, 2.0, False)])
def test_the_walls_laid_finer_than_the_size_are_not_graded_too(native, monkeypatch, t, h, fine):
    """The worker lays the flat faces of a wall thinner than h / 8 at half the size (cad_document_v9.md section 7). The walls'
    term counts those triangles, so the grading leaves them out and the count is near the mesh; graded too, it was 3 times
    the mesh. A wall of h / 8 or more, h / 8 itself included, is laid at the size and counted as before."""
    prepared, refusal = cad_mesh.prepare(shell(t), h, None)
    assert refusal is None, refusal

    def count():
        plc = cad_mesh.Plc(prepared["solid"])
        sizes = cad_mesh.SizeField(prepared["doc"], plc, h)
        whole = cad_mesh.count_tetrahedra(plc, sizes, float("inf"))
        assert sum(cad_mesh.body_shares(plc, sizes).values()) == pytest.approx(whole["estimate"], rel=1e-12)
        stopped = cad_mesh.count_tetrahedra(plc, sizes, 1.0)
        assert stopped["whole"] is False and stopped["graded_share"] < 0.2      # no curved surface set this count
        return whole["estimate"]
    counted, meshed = count(), len(mesh(shell(t), h))
    monkeypatch.setattr(cad_mesh, "FINE_WALL", float("inf"))
    graded = count()
    if fine:
        assert 0.8 * meshed <= counted <= 1.25 * meshed and graded > 2 * meshed, (counted, graded, meshed)
    else:
        assert counted == graded


def test_a_wall_thicker_than_the_threshold_is_not_locked(native):
    """t = 1.2 mm at h = 1 mm is above the size / THIN_SIZE (0.79 mm): the faces stay polygon facets,
    and no facet is locked."""
    prepared, refusal = cad_mesh.prepare(shell(1.2), 1.0, None)
    assert refusal is None, refusal
    assert cad_mesh.Plc(prepared["solid"]).locked == []
