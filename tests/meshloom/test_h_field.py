# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``h_field``: a graded size combined with ``h`` as one number or per region (request R4 of
the 3D geometry engine).

- Without ``h_field`` nothing changes; ``h=None, h_field=f`` meshes exactly as ``h=f``.
- With both, the size at a point is the smaller of its region's ``h`` and the field. The
  size fit is V8's graded gate, unchanged: r_e = edge length / h at the edge's midpoint
  (here min of the field and the smallest ``h`` of the regions around the edge), and at
  least 90 % of the edges have r_e / 1.281 in [0.5, 1.5]. (A first draft bounded every
  circumradius by 1.1 alpha min(h, field) and failed at 1.165: refinement leaves a
  tetrahedron whose circumcentre cannot be inserted after three tries, and without
  ``h_field`` ``sphere_in_box`` at h = 0.15 also reaches 1.106 times h, so a maximum is no
  gate; V8's share is.) The field refines inside a region that keeps its own coarser size
  elsewhere, and far from the field each region keeps its size.
- The point cap's default uses the smaller size: read from the thin-facet error, which
  names the cap, the cap with ``h`` and a constant field equals the cap with ``h`` set to the
  smaller of the two.
- ``h_field`` is refused when ``h`` is a function, or when it is not callable.
"""

import re

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from meshloom import RefineError, builder  # noqa: E402
from meshloom._core import mesh_plc  # noqa: E402

from geometry_defect_cases import CASES  # noqa: E402


def two_slabs():
    """[0,2] x [0,1] x [0,1] split at x = 1: regions "left" and "right"."""
    pts, idx = [], {}

    def p(q):
        q = tuple(float(x) for x in q)
        if q not in idx:
            idx[q] = len(pts)
            pts.append(q)
        return idx[q]

    facets = []
    for x0, x1 in ((0, 1), (1, 2)):
        for lp in ([(x0, 0, 0), (x0, 1, 0), (x1, 1, 0), (x1, 0, 0)], [(x0, 0, 1), (x1, 0, 1), (x1, 1, 1), (x0, 1, 1)],
                   [(x0, 0, 0), (x1, 0, 0), (x1, 0, 1), (x0, 0, 1)], [(x0, 1, 0), (x0, 1, 1), (x1, 1, 1), (x1, 1, 0)]):
            facets.append([[p(q) for q in lp]])
    for x in (0, 1, 2):
        facets.append([[p(q) for q in [(x, 0, 0), (x, 0, 1), (x, 1, 1), (x, 1, 0)]]])
    return dict(points=np.array(pts), facets=facets,
                region_points=[((0.5, 0.5, 0.5), "left"), ((1.5, 0.5, 0.5), "right")])


SPOT = np.array([0.5, 0.5, 0.5])


def field(x):
    """0.08 at the centre of the left slab, growing to 0.6 away from it."""
    return np.minimum(0.6, 0.08 + 0.5 * np.linalg.norm(x - SPOT, axis=1))


def circumradii(m):
    x = m["nodes"][m["tetrahedra"]]
    a, b, c = x[:, 1] - x[:, 0], x[:, 2] - x[:, 0], x[:, 3] - x[:, 0]
    num = (np.einsum("ij,ij->i", a, a)[:, None] * np.cross(b, c) + np.einsum("ij,ij->i", b, b)[:, None] * np.cross(c, a)
           + np.einsum("ij,ij->i", c, c)[:, None] * np.cross(a, b))
    v6 = np.einsum("ij,ij->i", a, np.cross(b, c))
    centre = x[:, 0] + num / (2 * v6[:, None])
    return np.linalg.norm(num, axis=1) / (2 * np.abs(v6)), centre


def digest(m):
    import hashlib
    d = hashlib.sha256()
    for k in ("nodes", "tetrahedra", "regions"):
        d.update(np.ascontiguousarray(m[k]).tobytes())
    return d.hexdigest()


def test_without_h_field_nothing_changes():
    kw = builder.sphere_in_box(0.3)
    assert digest(meshloom.generate3d(h=0.3, **kw)) == digest(meshloom.generate3d(h=0.3, h_field=None, **kw))
    a = mesh_plc(h=field, ratio=1.4, **{k: v for k, v in two_slabs().items()})
    b = mesh_plc(h=None, h_field=field, ratio=1.4, **{k: v for k, v in two_slabs().items()})
    assert digest(a) == digest(b)


@pytest.mark.parametrize("sizes", [{"left": 0.4, "right": 0.25}, {"left": 0.25, "right": 0.4}])
def test_the_smaller_size_wins(sizes):
    kw = two_slabs()
    both = meshloom.generate3d(h=sizes, h_field=field, **kw)
    alone = meshloom.generate3d(h=sizes, **kw)
    names = both["region_names"]
    r, centre = circumradii(both)
    region_h = np.array([sizes[names[i]] for i in both["regions"]])
    # V8's graded gate with h = min(field, smallest region h around the edge)
    tets = both["tetrahedra"]
    pairs = np.concatenate([tets[:, [a, b]] for a, b in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))])
    hs = np.tile(region_h, 6)
    pairs.sort(axis=1)
    order = np.lexsort((hs, pairs[:, 1], pairs[:, 0]))
    pairs, hs = pairs[order], hs[order]
    first = np.ones(len(pairs), dtype=bool)
    first[1:] = np.any(pairs[1:] != pairs[:-1], axis=1)
    e, eh = pairs[first], hs[first]               # each edge once, with its smallest region h
    x = both["nodes"]
    mid = 0.5 * (x[e[:, 0]] + x[e[:, 1]])
    re = np.linalg.norm(x[e[:, 1]] - x[e[:, 0]], axis=1) / np.minimum(eh, field(mid)) / 1.281
    inside = float(np.mean((re >= 0.5) & (re <= 1.5)))
    assert inside >= 0.90, inside
    # the field refines the left slab near its centre, below that slab's own size
    near = np.linalg.norm(centre - SPOT, axis=1) < 0.15
    assert near.sum() > 0 and np.all(r[near] <= 0.25)
    r_alone, c_alone = circumradii(alone)
    near_alone = np.linalg.norm(c_alone - SPOT, axis=1) < 0.15
    assert r[near].max() < r_alone[near_alone].max()
    assert len(both["tetrahedra"]) > len(alone["tetrahedra"])
    # far from it the field (0.6) is above both sizes: the region's own size holds
    far = np.linalg.norm(centre - SPOT, axis=1) > 1.2
    rh_alone = np.array([sizes[alone["region_names"][i]] for i in alone["regions"]])
    for name, hh in sizes.items():
        sel = far & (region_h == hh)
        if sel.sum():
            assert abs(np.median(r[sel]) - np.median(r_alone[rh_alone == hh])) <= 0.25 * hh, name


def cap_of(**kw):
    """The point cap refinement used, from the thin-facet RefineError that names it."""
    c = CASES["strip"]
    with pytest.raises(RefineError) as e:
        mesh_plc(np.array(c["points"]), c["facets"], region_points=c["region_points"], **kw)
    return int(re.search(r"more than the cap of (\d+)", str(e.value)).group(1))


def test_the_cap_uses_the_smaller_size():
    h = 0.0016
    names = [n for _, n in CASES["strip"]["region_points"]]
    plain = cap_of(h=h)
    assert cap_of(h={n: h for n in names}) == plain
    assert cap_of(h=h, h_field=lambda x: np.full(len(x), 2 * h)) == plain
    assert cap_of(h=h, h_field=lambda x: np.full(len(x), h / 2)) == cap_of(h=h / 2)


@pytest.mark.parametrize("call", [
    lambda kw: meshloom.generate3d(h=field, h_field=field, **kw),
    lambda kw: meshloom.generate3d(h=0.3, h_field=0.2, **kw),
    lambda kw: mesh_plc(h=field, h_field=field, **kw),
])
def test_refused(call):
    with pytest.raises(ValueError):
        call(two_slabs())

