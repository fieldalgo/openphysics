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


def pocketed(left):
    """A 60 x 60 x 2 mm slab with a pocket of 12 mm from below that leaves ``left`` mm over it: 4 % of its top is that thin."""
    doc = dict(copy.deepcopy(CASES["fixtures"]["b8_thin_shell"]))
    outline, extrude = copy.deepcopy(doc["commands"][0]), copy.deepcopy(doc["commands"][1])
    def box(sketch, body, x0, size, depth, operation, eid):
        s = copy.deepcopy(outline)
        renamed = {**{p["id"]: f"{sketch}-{p['id']}" for p in s["points"]}, **{l["id"]: f"{sketch}-{l['id']}" for l in s["lines"]}}
        xy = {"a": [x0, x0], "b": [x0 + size, x0], "c": [x0 + size, x0 + size], "d": [x0, x0 + size]}
        s.update(id=sketch, points=[dict(id=renamed[k], xy=v) for k, v in xy.items()],
                 lines=[dict(id=renamed[l["id"]], start=renamed[l["start"]], end=renamed[l["end"]]) for l in s["lines"]])
        for c in s["constraints"]:
            c["id"] = f"{sketch}-{c['id']}"
            for key in ("point", "line"):
                if key in c:
                    c[key] = renamed[c[key]]
            if c["kind"] in ("coordinate", "length"):
                c["value"] = x0 if c["kind"] == "coordinate" else size
        return [s, dict(extrude, id=eid, sketch=sketch, body=body, operation=operation, depth=depth)]
    doc["commands"] = box("sketch1", "body3", 0, 60, 2, "new", "extrude2") + box("sketch4", "body3", 10, 12, 2 - left, "cut", "extrude5")
    return dict(doc, next_id=6)


@pytest.mark.parametrize("doc,h", [(shell(0.1), 2.0), (shell(0.1), 1.0), (shell(0.3), 2.0), (pocketed(0.3), 4.0), (pocketed(0.7), 4.0)],
                         ids=["0.1 at 2", "0.1 at 1", "0.3 at 2", "a slab with a 0.3 mm spot", "a slab with a 0.7 mm spot"])
def test_the_flat_faces_of_thin_walls_are_not_graded_too(native, monkeypatch, doc, h):
    """The walls' term counts their triangles, so the grading leaves them out (cad_document_v16.md section 21.3). Where the
    worker lays them at half the size, as it does the whole top of the slab whose thinnest spot is under h / 8, the count
    with both was over twice the mesh."""
    prepared, refusal = cad_mesh.prepare(copy.deepcopy(doc), h, None)
    assert refusal is None, refusal

    def count():
        plc = cad_mesh.Plc(prepared["solid"])
        sizes = cad_mesh.SizeField(prepared["doc"], plc, h)
        whole = cad_mesh.count_tetrahedra(plc, sizes, float("inf"))
        assert sum(cad_mesh.body_shares(plc, sizes).values()) == pytest.approx(whole["estimate"], rel=1e-12)
        stopped = cad_mesh.count_tetrahedra(plc, sizes, 1.0)
        assert stopped["whole"] is False and stopped["graded_share"] < 0.2      # no curved surface set this count
        return whole["estimate"]
    counted, meshed = count(), len(mesh(doc, h))
    assert 0.75 * meshed <= counted <= 1.4 * meshed, (counted, meshed)
    monkeypatch.setattr(cad_mesh, "WALL_SHARE", float("inf"))
    assert count() > counted


def test_a_thick_face_with_a_thin_spot_stays_graded(native):
    """Of the 3.6 mm slab at 4 mm (a wall is thinner than 4 / 1.26 = 3.17 mm) only the pocket's 4 % is a thin wall: its top
    keeps its grading."""
    doc = pocketed(0.5)
    doc["commands"][1]["depth"], doc["commands"][3]["depth"] = 3.6, 3.1
    prepared, refusal = cad_mesh.prepare(doc, 4.0, None)
    assert refusal is None, refusal
    plc = cad_mesh.Plc(prepared["solid"])
    cad_mesh.count_tetrahedra(plc, cad_mesh.SizeField(prepared["doc"], plc, 4.0), float("inf"))
    tops = [t for t in plc.body_tags["body3"] if plc.tag_triangles(t)[..., 2].min() > 3.6 - 1e-9]
    assert tops and not set(tops) & set(plc.flat_walls["body3"])


def test_a_wall_thicker_than_the_threshold_is_not_locked(native):
    """t = 1.2 mm at h = 1 mm is above the size / THIN_SIZE (0.79 mm): the faces stay polygon facets,
    and no facet is locked."""
    prepared, refusal = cad_mesh.prepare(shell(1.2), 1.0, None)
    assert refusal is None, refusal
    assert cad_mesh.Plc(prepared["solid"]).locked == []
