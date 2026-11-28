# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``facet_faces``: the mesh faces on each input facet, interior facets included (request
R2 of the 3D geometry engine).

For every input facet of each case, its faces must:
- lie on the facet's plane: exactly on an axis-aligned plane, else within V3(b)'s bound;
- tile it: the areas sum to the facet's area within 1e-12, and every edge used once by
  the facet's faces lies on one of the facet's input edges;
- sit where the facet is: on the domain's boundary, one tetrahedron, and the same faces
  as ``boundary_faces``; inside it, two tetrahedra, of the regions on the facet's two
  sides;
- be wound as documented: outward from the only tetrahedron, from the lower region to
  the higher, and with one region on both sides outward from the lower-numbered
  tetrahedron.

The cases are a sphere inside a box, a box inside a box (and the same with one region
name for both, so its inner facets have one region on both sides), a box standing on a
larger box (a facet inside a coplanar facet, whose faces belong to both), and a
cylinder through layer planes from the samplers of request R1.
"""

from fractions import Fraction as F
import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from meshloom import builder as B  # noqa: E402


def box_loops(lo, hi):
    (x0, y0, z0), (x1, y1, z1) = lo, hi
    return [[(x0, y0, z0), (x0, y1, z0), (x1, y1, z0), (x1, y0, z0)],
            [(x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1)],
            [(x0, y0, z0), (x1, y0, z0), (x1, y0, z1), (x0, y0, z1)],
            [(x0, y1, z0), (x0, y1, z1), (x1, y1, z1), (x1, y1, z0)],
            [(x0, y0, z0), (x0, y0, z1), (x0, y1, z1), (x0, y1, z0)],
            [(x1, y0, z0), (x1, y1, z0), (x1, y1, z1), (x1, y0, z1)]]


class PLC:
    def __init__(self):
        self.points, self.index, self.facets = [], {}, []

    def p(self, q):
        q = tuple(float(x) for x in q)
        if q not in self.index:
            self.index[q] = len(self.points)
            self.points.append(q)
        return self.index[q]

    def facet(self, *loops):
        self.facets.append([[self.p(q) for q in lp] for lp in loops])

    def kw(self, **extra):
        return dict(points=np.array(self.points), facets=self.facets,
                    facet_tags=[f"f{i}" for i in range(len(self.facets))], **extra)


def plane_area(P, loops):
    """Area of a planar facet (outer loop minus holes) and its Newell normal."""
    def newell(lp):
        n = np.zeros(3)
        for a, b in zip(lp, lp[1:] + lp[:1]):
            n += np.cross(P[a], P[b])
        return n
    n0 = newell(loops[0])
    u = n0 / np.linalg.norm(n0)
    area = abs(n0 @ u) / 2 - sum(abs(newell(lp) @ u) / 2 for lp in loops[1:])
    return area, u


def check(m, kw, sides):
    """``sides``: for each facet, None for a facet of the domain's boundary, or the set of
    region names on its two sides (one name if the same region is on both)."""
    P = np.asarray(kw["points"])
    diag = float(np.linalg.norm(P.max(0) - P.min(0)))
    nodes = m["nodes"]
    q = [[F(x) for x in p] for p in nodes.tolist()]
    tets = m["tetrahedra"].tolist()
    regions = m["regions"].tolist()
    names = m["region_names"]
    owners = {}
    for t, v in enumerate(tets):
        for i in range(4):
            owners.setdefault(tuple(sorted(v[:i] + v[i + 1:])), []).append((t, v[i]))

    def det(a, b, c, d):
        u, v, w = ([q[x][i] - q[a][i] for i in range(3)] for x in (b, c, d))
        return u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0]) + \
            u[2] * (v[0] * w[1] - v[1] * w[0])

    assert len(m["facet_faces"]) == len(kw["facets"])
    for fi, (loops, faces) in enumerate(zip(kw["facets"], m["facet_faces"])):
        assert faces.ndim == 2 and faces.shape[1] == 3 and len(faces), f"facet {fi} has no faces"
        area, u = plane_area(P, loops)
        # on the plane
        o = P[loops[0][0]]
        axis = [a for a in range(3) if abs(u[a]) == 1.0]
        for x in np.unique(faces):
            if axis:
                assert q[x][axis[0]] == F(o[axis[0]]), f"facet {fi}: node {x} off its plane"
            else:
                assert abs((nodes[x] - o) @ u) <= 4 * 2.0 ** -52 * diag, f"facet {fi}: node {x} off its plane"
        # tiles it
        x = nodes[faces]
        got = np.linalg.norm(np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]), axis=1).sum() / 2
        assert abs(got - area) <= 1e-12 * area, (fi, got, area)
        edges = {}
        for f in faces.tolist():
            for a, b in ((f[0], f[1]), (f[1], f[2]), (f[2], f[0])):
                edges[tuple(sorted((a, b)))] = edges.get(tuple(sorted((a, b))), 0) + 1
        inputs = [(P[lp[i]], P[lp[(i + 1) % len(lp)]]) for lp in loops for i in range(len(lp))]
        for (a, b), n in edges.items():
            if n != 1:
                continue
            for pa, pb in inputs:
                d = pb - pa
                ok = all(np.linalg.norm(np.cross(nodes[v] - pa, d)) <= 8 * 2.0 ** -52 * diag * np.linalg.norm(d)
                         and -1e-12 <= (nodes[v] - pa) @ d / (d @ d) <= 1 + 1e-12 for v in (a, b))
                if ok:
                    break
            else:
                raise AssertionError(f"facet {fi}: edge {a}-{b} on the faces' rim is on no input edge")
        # where it is, and its winding
        side = set()
        for f in faces.tolist():
            own = owners[tuple(sorted(f))]
            if sides[fi] is None:
                assert len(own) == 1, f"facet {fi}: a boundary facet's face inside the domain"
            else:
                assert len(own) == 2, f"facet {fi}: an inner facet's face on the boundary"
            if len(own) == 1:
                src = own[0]
            else:
                src = min(own, key=lambda o: (regions[o[0]], o[0]))
            assert det(*f, src[1]) < 0, f"facet {fi}: face {f} wound the wrong way"
            side |= {names[regions[t]] for t, _ in own}
        if sides[fi] is not None:
            assert side == set(sides[fi]), (fi, side, sides[fi])
    by_tag = m["boundary_faces"]
    for fi, s in enumerate(sides):
        if s is None:
            tag = kw["facet_tags"][fi]
            want = sorted(tuple(f) for f in by_tag[tag].tolist())
            got = sorted(tuple(f) for f in m["facet_faces"][fi].tolist())
            if sum(1 for t in kw["facet_tags"] if t == tag) == 1:
                assert got == want, f"facet {fi}: not the boundary faces of its tag"
    for tag, f in m["facet_faces_by_tag"].items():
        idx = [i for i, t in enumerate(kw["facet_tags"]) if t == tag]
        if not idx:
            continue
        assert len(f) == sum(len(m["facet_faces"][i]) for i in idx)


@pytest.mark.parametrize("h", [0.4, 0.25])
def test_box_in_box(h):
    c = PLC()
    for lp in box_loops((0, 0, 0), (2, 2, 2)):
        c.facet(lp)
    for lp in box_loops((0.5, 0.5, 0.5), (1.5, 1.25, 1.5)):
        c.facet(lp)
    kw = c.kw(region_points=[((0.1, 0.1, 0.1), "outer"), ((1.0, 1.0, 1.0), "inner")])
    m = meshloom.generate3d(h=h, **kw)
    check(m, kw, [None] * 6 + [("outer", "inner")] * 6)


def test_one_region_on_both_sides():
    """The inner box's facets with one region name on both sides: faces wound outward from
    their lower-numbered tetrahedron, still listed."""
    c = PLC()
    for lp in box_loops((0, 0, 0), (2, 2, 2)):
        c.facet(lp)
    for lp in box_loops((0.5, 0.5, 0.5), (1.5, 1.25, 1.5)):
        c.facet(lp)
    kw = c.kw(region_points=[((0.1, 0.1, 0.1), "m"), ((1.0, 1.0, 1.0), "m")])
    m = meshloom.generate3d(h=0.4, **kw)
    assert m["region_names"] == ["m"] and all(len(k) == 0 for k in m["interfaces"].values())
    check(m, kw, [None] * 6 + [("m",)] * 6)


def test_a_facet_inside_a_coplanar_facet():
    """A box standing on a larger box: the small box's bottom lies inside the large box's top,
    so the faces there belong to both facets."""
    c = PLC()
    for lp in box_loops((0, 0, 0), (2, 2, 1)):
        c.facet(lp)
    for lp in box_loops((0.5, 0.5, 1), (1.5, 1.5, 2)):
        c.facet(lp)
    kw = c.kw(region_points=[((1.0, 1.0, 0.5), "base"), ((1.0, 1.0, 1.5), "top")])
    m = meshloom.generate3d(h=0.4, **kw)
    # the large top (facet 1) is partly boundary, partly interface: check it by hand
    sides = [None] * 12
    sides[1] = "mixed"
    sides[6] = ("base", "top")       # the small box's bottom
    big_top = m["facet_faces"][1]
    small_bottom = m["facet_faces"][6]
    shared = {tuple(sorted(f)) for f in big_top.tolist()} & {tuple(sorted(f)) for f in small_bottom.tolist()}
    assert len(shared) == len(small_bottom) > 0
    x = m["nodes"][big_top]
    area = np.linalg.norm(np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]), axis=1).sum() / 2
    assert abs(area - 4.0) <= 1e-12 * 4.0
    rest = [s if s != "mixed" else None for s in sides]
    keep = [i for i in range(12) if i != 1]
    sub = dict(kw, facets=[kw["facets"][i] for i in keep], facet_tags=[kw["facet_tags"][i] for i in keep])
    msub = dict(m, facet_faces=[m["facet_faces"][i] for i in keep])
    check(msub, sub, [rest[i] for i in keep])


@pytest.mark.parametrize("h", [0.3, 0.2])
def test_sphere_in_box(h):
    kw = B.sphere_in_box(h)
    m = meshloom.generate3d(h=h, **kw)
    n = len(kw["facets"])
    sides = [None] * 6 + [("box", "ball")] * (n - 6)
    check(m, kw, sides)


def test_cylinder_through_layer_planes():
    levels, h = (0.0, 0.4, 1.0), 0.2
    c = B.cylinder_side((0.0, 0.0), 0.3, levels, h)
    p = PLC()
    for xyz in c["points"].tolist():
        p.p(xyz)
    ring = [r.tolist() for r in c["rings"]]

    def corner(sx, sy, z):
        return p.p((float(sx), float(sy), float(z)))

    sides = []
    for j, z in enumerate(levels):
        square = [corner(-1, -1, z), corner(1, -1, z), corner(1, 1, z), corner(-1, 1, z)]
        p.facets.append([square, ring[j]])
        sides.append(None if j in (0, len(levels) - 1) else ("layer0", "layer1"))
    for j in range(len(levels) - 1):
        for (ax, ay), (bx, by) in (((-1, -1), (1, -1)), ((1, -1), (1, 1)), ((1, 1), (-1, 1)), ((-1, 1), (-1, -1))):
            p.facets.append([[corner(ax, ay, levels[j]), corner(bx, by, levels[j]), corner(bx, by, levels[j + 1]),
                              corner(ax, ay, levels[j + 1])]])
            sides.append(None)
    p.facets.append([ring[0]])
    sides.append(None)
    p.facets.append([ring[-1]])
    sides.append(None)
    locked = []
    for t in c["triangles"].tolist():
        locked.append(len(p.facets))
        p.facets.append([t])
        z = c["points"][t, 2].mean()
        sides.append(("via", "layer0" if z < levels[1] else "layer1"))
    kw = p.kw(region_points=[((0.0, 0.0, 0.5), "via"), ((0.8, 0.8, 0.2), "layer0"), ((0.8, 0.8, 0.7), "layer1")],
              locked_facets=locked)
    m = meshloom.generate3d(h=h, **kw)
    check(m, kw, sides)


def test_mesh_plc_lists_every_facet():
    from meshloom._core import mesh_plc
    c = PLC()
    for lp in box_loops((0, 0, 0), (1, 1, 1)):
        c.facet(lp)
    m = mesh_plc(np.array(c.points), c.facets)
    assert len(m["facet_faces"]) == 6 and all(len(f) == 2 for f in m["facet_faces"])
    for i, f in enumerate(m["facet_faces"]):
        assert sorted(map(tuple, f.tolist())) == sorted(map(tuple, m["boundary_faces"][i].tolist()))
