# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The advice to try a smaller mesh size (cad_document_v16.md section 21.5).

A mesh refused for nearly flat tetrahedra, or stopped at the time limit, says that a smaller size may be worth trying where thin triangles on the flat
faces of thin walls come from the target size, and not where the size is already small, where a body's own size sets
the mesh, where the smaller size would pass the run's element limit, or where the triangles are regular. The plate is
built here point by point: one long edge is divided finely and the edge across it coarsely, as the rim of a public
part's floor is beside its lattice. The mesher itself is replaced, so that only the answer is tested; the compiled
kernel is still needed to read the plate.
"""
import json
import subprocess
from types import SimpleNamespace

import pytest

from simcase.studio import cad_mesh, cad_replay

pytestmark = pytest.mark.skipif(not pytest.importorskip("meshloom").kernel_available(), reason="compiled mesher required")

REFUSED = "The volume mesh fails its sliver check in body1."
SLIVER = dict(ok=False, code="CAD_MESH_QUALITY", refused=REFUSED,
              params=dict(reason="sliver", body="body1", min_ratio=2.8e-20))


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


def plate(fine, coarse, length=100.0, width=30.0, t=1.0):
    """A length x width x t plate, its two large faces fans of locked triangles between an edge of ``fine`` segments and
    one of ``coarse``."""
    points, facets, tags = [], [], []

    def row(n, y, z):
        first = len(points)
        points.extend([length * i / n, y, z] for i in range(n + 1))
        return list(range(first, first + n + 1))
    rows = {z: (row(fine, 0.0, z), row(coarse, width, z)) for z in (0.0, t)}
    for z, (a, b) in rows.items():
        i = j = 0
        while i < fine or j < coarse:
            if j == coarse or (i < fine and (i + 1) / fine <= (j + 1) / coarse):
                tri, i = [a[i], a[i + 1], b[j]], i + 1
            else:
                tri, j = [a[i], b[j + 1], b[j]], j + 1
            facets.append([tri if z else tri[::-1]])
            tags.append("body1/top" if z else "body1/bottom")
    locked = list(range(len(facets)))
    (a0, b0), (a1, b1) = rows[0.0], rows[t]
    for name, loop in (("front", a0 + a1[::-1]), ("back", b1 + b0[::-1]), ("left", [a0[0], a1[0], b1[0], b0[0]]),
                       ("right", [a0[-1], b0[-1], b1[-1], a1[-1]])):
        facets.append([loop])
        tags.append(f"body1/{name}")
    measure = dict(volume=length * width * t, area=2 * (length * width + length * t + width * t))
    return dict(kernel_commit="test", protocol=0, bodies=[dict(id="body1", measure=measure, face_table=[])], contacts=[],
                plc=dict(version=2, vertices_mm=points, facets=facets, tags=tags, locked=locked, curved=[], holes=[],
                         regions=[dict(body="body1", seed_mm=[length / 2, width / 2, t / 2])]))


def refused(monkeypatch, answer=SLIVER, h=40.0, solve=None, fine=200, coarse=3, **doc):
    """The route's answer for the plate at ``h`` mm when the meshing process gives ``answer``."""
    def run_process(args, **options):
        if isinstance(answer, Exception):
            raise answer
        return SimpleNamespace(stdout=json.dumps(answer))
    monkeypatch.setattr(cad_replay, "run_process", run_process)
    prepared = dict(solid=plate(fine, coarse), doc=dict(unit="mm", **doc), settings=dict(h_mm=h, quality="practical", alpha=1.0))
    return cad_mesh.mesh(prepared, jobs=Jobs(), solve=solve, fresh=True)


def test_thin_triangles_of_the_target_size_recommend_a_smaller_one(monkeypatch):
    got = refused(monkeypatch)
    assert got["params"] == dict(SLIVER["params"], smaller_size=True, h_mm=40.0)
    assert (got["ok"], got["code"]) == (False, "CAD_MESH_QUALITY")
    # what was said stays, and what is added promises nothing
    assert got["refused"] == REFUSED + " A mesh size smaller than 40 mm may also be worth trying."


@pytest.mark.parametrize("change", [
    dict(h=120.0),                                                   # shorter than half the size: the part's detail sets them
    dict(fine=6),                                                    # regular triangles
    dict(bodies=[dict(body="body1", mesh_size=20.0)]),               # the body's own size, not the target, sets the mesh
])
def test_no_advice_where_a_smaller_target_would_not_help(monkeypatch, change):
    assert refused(monkeypatch, **change) == SLIVER


def test_no_advice_at_a_size_that_is_already_small():
    solid = plate(200, 20)
    plc = cad_mesh.Plc(solid)
    # the same thin triangles are at most a third of the size at 100 mm and longer than half of it at 40 mm
    assert cad_mesh.thin_fan_share(plc, cad_mesh.SizeField({}, plc, 100.0), ["body1"]) == 0
    assert cad_mesh.thin_fan_share(plc, cad_mesh.SizeField({}, plc, 40.0), ["body1"]) > cad_mesh.THIN_FAN_SHARE
    # a surface laid at a small size is regular where the detail is as fine as the size
    fine = cad_mesh.Plc(plate(200, 200, width=1.0))
    assert cad_mesh.thin_fan_share(fine, cad_mesh.SizeField({}, fine, 0.5), ["body1"]) == 0


def test_no_advice_where_the_smaller_size_would_pass_the_limit(monkeypatch):
    monkeypatch.setattr(cad_mesh, "SMALLER_SIZE", 0.05)              # 2 mm, where the target size sets the count
    prepared = dict(solid=plate(200, 3), doc=dict(unit="mm"), settings=dict(h_mm=40.0))
    plc = cad_mesh.Plc(prepared["solid"])
    at, smaller = (cad_mesh.estimate_tetrahedra(plc, cad_mesh.SizeField({}, plc, h), 1e9) for h in (40.0, 2.0))
    assert at < smaller - 2
    assert "smaller_size" in cad_mesh.with_smaller_size(SLIVER, prepared, at, smaller + 1)["params"]
    assert cad_mesh.with_smaller_size(SLIVER, prepared, at, smaller - 1) == SLIVER
    # a mesh already counted past the limit (a heat run is meshed up to 1.5 times it) is not told to have more
    assert cad_mesh.with_smaller_size(SLIVER, prepared, smaller + 2, smaller + 1) == SLIVER
    # the route compares with the run's own limit: a structure's is the lower one
    monkeypatch.setattr(cad_mesh, "DEFAULT_ELEMENT_COUNT_LIMIT", int(at) + 1)
    monkeypatch.setattr(cad_mesh, "HEAT_ELECTRIC_LIMIT", int(smaller) + 1)
    assert "smaller_size" in refused(monkeypatch)["params"]
    assert refused(monkeypatch, solve=(["structural"], 0)) == SLIVER


@pytest.mark.parametrize("answer", [
    dict(ok=False, code="CAD_MESH_QUALITY", refused="x", params=dict(reason="mesher", stage="recovery", body="body1")),
    dict(ok=False, code="CAD_MESH_QUALITY", refused="x", params=dict(reason="volume", body="body1")),
])
def test_other_refusals_stay_as_they_are(monkeypatch, answer):
    assert refused(monkeypatch, answer) == answer


def test_a_mesh_stopped_at_the_time_limit_gets_the_same_advice(monkeypatch):
    stopped = subprocess.TimeoutExpired("mesh", 180)
    got = refused(monkeypatch, stopped)
    assert (got["ok"], got["code"], got["params"]) == (False, "CAD_MESH_TIMEOUT", dict(smaller_size=True, h_mm=40.0))
    assert got["refused"] == "CAD volume meshing timed out. A mesh size smaller than 40 mm may also be worth trying."
    # and none where the triangles are not the size's doing: there a smaller size would only take longer
    assert refused(monkeypatch, stopped, fine=6) == dict(ok=False, code="CAD_MESH_TIMEOUT", refused="CAD volume meshing timed out.")


def test_a_run_out_of_time_keeps_its_refusal(monkeypatch):
    def over(*args):
        raise cad_replay.OutOfTime("run")
    monkeypatch.setattr(cad_mesh, "thin_fan_share", over)
    assert refused(monkeypatch) == SLIVER
