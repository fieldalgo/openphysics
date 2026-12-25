# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The count's integral near faces with a mesh size (cad_mesh._face_excess): the same double as from the octree with every
cube measured, and the time it takes where a small size lies on large faces."""
import math
import time
from types import SimpleNamespace

import numpy as np
import pytest

from simcase import TETRAHEDRA_PER_VOLUME
from simcase.studio import cad_mesh, cad_near
from test_studio_cad_near import box, tube


def model(parts):
    """A PLC of closed bodies ``{body: (points, triangles)}``, one facet each, with what the count reads of it."""
    points, triangles, start = [], [], 0
    for p, rows in parts.values():
        points.append(p)
        triangles.append(np.asarray(rows) + start)
        start += len(p)
    points, facets = np.concatenate(points), {b: [i] for i, b in enumerate(parts)}
    return SimpleNamespace(bodies=list(parts), points=points, triangles=triangles, body_facets=facets,
                           body_triangles=lambda b: points[triangles[facets[b][0]]],
                           measures={b: dict(bbox=dict(min=p.min(axis=0), max=p.max(axis=0))) for b, (p, _) in parts.items()})


class Sizes:
    """h, the bodies' own sizes and ``faces`` [(size, triangles)], as cad_mesh.SizeField has them."""

    def __init__(self, h, faces, own=None):
        self.faces, self.own, self.h = faces, own or {}, h
        self.smallest = min([h, *self.own.values(), *(s for s, _ in faces)])
        self.near = [(s, cad_near.Nearest(tri)) for s, tri in faces]

    def body_size(self, body):
        return min(self.h, self.own.get(body, math.inf))

    def faces_at(self, x):
        return np.min([s + near(x) / 2 for s, near in self.near], axis=0)


def every_cube(plc, sizes, limit=math.inf):
    """The octree with every cube measured, level by level: what ``_face_excess`` was before it left any out."""
    largest = max(sizes.body_size(b) for b in plc.bodies)
    lo = np.min([plc.measures[b]["bbox"]["min"] for b in plc.bodies], axis=0) - 1e-9
    hi = np.max([plc.measures[b]["bbox"]["max"] for b in plc.bodies], axis=0) + 1e-9
    edge = float((hi - lo).max())
    corners = np.array([[i, j, k] for i in (-1, 1) for j in (-1, 1) for k in (-1, 1)])
    centres, excess = (lo + edge / 2)[None, :], dict.fromkeys(plc.bodies, 0.0)
    while len(centres):
        half_diag, field = edge * math.sqrt(3) / 2, sizes.faces_at(centres)
        near = field - half_diag / 2 < largest
        done = edge <= np.maximum(field[near] - half_diag / 2, sizes.smallest)
        leaves, centres = centres[near][done], centres[near][~done]
        if len(leaves):
            s_face = sizes.faces_at((leaves[:, None, :] + corners[None] * (edge / (2 * math.sqrt(3)))).reshape(-1, 3)).reshape(-1, 8)
            for b in plc.bodies:
                s_b, within = sizes.body_size(b), cad_mesh.winding_inside(leaves, plc.body_triangles(b))
                active = (s_face.min(axis=1) < s_b) & within
                if active.any():
                    term = (1 / np.minimum(s_face[active], s_b) ** 3 - 1 / s_b ** 3).mean(axis=1)
                    excess[b] += float(edge ** 3 * term.sum())
            if sum(excess.values()) > limit:
                break
        edge /= 2
        centres = (centres[:, None, :] + corners[None] * (edge / 2)).reshape(-1, 3)
    return excess


def cases():
    plate, column = box((0, 0, 0), (30, 20, 1.5)), tube(4.0, 12.0, 40, 6, (12.3, 9.1, 1.5))
    side = lambda part, *rows: part[0][part[1][list(rows)]]                                                  # noqa: E731
    yield "a thin plate", {"a": plate}, 4.0, [(0.4, side(plate, 0, 1)), (0.9, side(plate, 4, 5))], {}
    yield "a cylinder on a plate, each with its size", {"a": plate, "b": column}, 5.0, [(0.5, side(column, *range(0, 60)))], {"b": 1.1}
    far = tube(3.0, 9.0, 24, 4, (4e3, -2e3, 1e3))
    yield "far from the origin", {"a": far}, 3.0, [(0.3, side(far, 0, 1, 2, 3))], {}
    shell = [np.concatenate([box((0, 0, 0), (9, 9, 9))[0], box((1, 1, 1), (8, 8, 8))[0]]),
             np.concatenate([box((0, 0, 0), (9, 9, 9))[1], box((1, 1, 1), (8, 8, 8))[1][:, ::-1] + 8])]
    yield "a closed shell", {"a": shell}, 3.0, [(0.35, side(shell, 13, 14))], {}
    spread = [column[0], column[1][:-1]]
    yield "a surface left open", {"a": spread}, 4.0, [(0.5, side(spread, 0, 1, 2))], {}


@pytest.mark.parametrize("name, parts, h, faces, own", list(cases()), ids=[c[0] for c in cases()])
def test_the_cubes_left_out_change_no_bit(name, parts, h, faces, own, monkeypatch):
    plc, sizes = model(parts), Sizes(h, faces, own)
    want = every_cube(plc, sizes)
    assert max(want.values()) > 0
    total = lambda e: sum(e.values())                                                                        # noqa: E731
    assert cad_mesh._face_excess(plc, sizes, total, math.inf) == want
    # stopped by its limit after the same level
    limit = 0.4 * sum(want.values())
    assert cad_mesh._face_excess(plc, sizes, total, limit) == every_cube(plc, sizes, limit)
    # nor do the threads or the size of the blocks
    monkeypatch.setattr(cad_mesh.os, "cpu_count", lambda: 1)
    monkeypatch.setattr(cad_mesh, "CUBES_AT_ONCE", 160)
    assert cad_mesh._face_excess(plc, sizes, total, math.inf) == want


def test_a_small_size_on_large_faces_is_counted_in_seconds():
    """300 x 300 x 9.375 mm with 0.9 mm on its two large faces and two of its sides at a size of 15 mm: 17 minutes were not
    enough when every cube within 28 mm of the faces was measured against every triangle near it."""
    part = box((0, 0, 0), (300, 300, 9.375))
    plc, sizes = model({"a": part}), Sizes(15.0, [(0.9, part[0][part[1][[0, 1, 2, 3, 4, 5, 8, 9]]])])
    start = time.perf_counter()
    excess = cad_mesh._face_excess(plc, sizes, lambda e: 0.0, math.inf)["a"]
    took = time.perf_counter() - start
    # the integral itself: 1 / (0.9 + d / 2)^3 from both large faces to the middle; the two sides add under 4 %. The
    # thickness is 300 / 32, so that the cubes end on the faces
    middle = 9.375 / 2
    large = 300 * 300 * (2 / 0.9 ** 2 - 2 / (0.9 + middle / 2) ** 2 - 9.375 / 15 ** 3)
    assert large < excess < 1.05 * large
    assert took < 120, took                                                 # 15 s on 4 cores of 2.1 GHz


def test_a_count_far_past_its_limit_ends_early(monkeypatch):
    """0.05 mm on the same faces: about five hundred million elements, of which the count sees no more than it needs."""
    part = box((0, 0, 0), (300, 300, 12))
    plc, sizes = model({"a": part}), Sizes(15.0, [(0.05, part[0][part[1][:4]])])
    measured, at = [], cad_near.Field.at
    monkeypatch.setattr(cad_near.Field, "at", lambda self, x, lists: measured.append(len(x)) or at(self, x, lists))
    limit = 1.35e6 / TETRAHEDRA_PER_VOLUME
    excess = cad_mesh._face_excess(plc, sizes, lambda e: e["a"], limit)["a"]
    assert limit < excess < 2 * 300 * 300 / 0.05 ** 2 and sum(measured) < 3e7
