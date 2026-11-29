# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Inputs with two parts a gap d apart and no facet joining them (2026-11-29). d is given
relative to the input's bounding-box diagonal.

- ``box_in_box``: an inner box whose bottom face is parallel to the outer box's, d above it.
- ``shells``: two concentric spheres of radius 0.5 and 0.5 + d, free (not locked), inside a
  third; their facets are parallel in doubles in pairs.
- ``sphere_near_face``: a locked sphere whose lowest vertex is d above a box face; its facets
  meet the face's plane below 60 degrees, so the facet-facet small-angle rule applies.
- ``wedge``: a triangular prism whose lower edge runs d above a slab; its faces meet the
  slab's plane at ``angle`` degrees, optionally rising by ``tilt`` along the edge.
"""

import math

import numpy as np

from meshloom import builder


class _Points:
    def __init__(self):
        self.xyz, self.idx = [], {}

    def __call__(self, q):
        q = tuple(float(x) for x in q)
        if q not in self.idx:
            self.idx[q] = len(self.xyz)
            self.xyz.append(q)
        return self.idx[q]


def _box(p, lo, hi):
    (x0, y0, z0), (x1, y1, z1) = lo, hi
    c = lambda i, j, k: p(((x0, x1)[i], (y0, y1)[j], (z0, z1)[k]))
    return [[[c(0, 0, 0), c(0, 1, 0), c(1, 1, 0), c(1, 0, 0)]], [[c(0, 0, 1), c(1, 0, 1), c(1, 1, 1), c(0, 1, 1)]],
            [[c(0, 0, 0), c(1, 0, 0), c(1, 0, 1), c(0, 0, 1)]], [[c(1, 1, 0), c(0, 1, 0), c(0, 1, 1), c(1, 1, 1)]],
            [[c(0, 1, 0), c(0, 0, 0), c(0, 0, 1), c(0, 1, 1)]], [[c(1, 0, 0), c(1, 1, 0), c(1, 1, 1), c(1, 0, 1)]]]


def box_in_box(rel, h=0.25):
    d = rel * math.sqrt(4 + 4 + 2.25)
    p = _Points()
    f = _box(p, (0, 0, 0), (2, 2, 1.5)) + _box(p, (0.5, 0.5, d), (1.5, 1.5, 1.0))
    return dict(points=np.array(p.xyz), facets=f, h=h,
                region_points=[((0.1, 0.1, 0.1), "outer"), ((1.0, 1.0, 0.5), "inner")])


def shells(rel, h=0.25):
    d = rel * math.sqrt(12.0)
    a = builder.nested_spheres(h, radii=(0.5, 0.5 + d, 0.9), names=("core", "shell", "outer"))
    pts = np.asarray(a["points"], dtype=float)
    # the shell's seed on the ray through an inner vertex (both spheres put theirs on the same rays)
    v = pts[a["facets"][[i for i, t in enumerate(a["facet_tags"]) if t == "sphere0"][0]][0][0]]
    seeds = [(tuple(a["region_points"][0][0]), "core"), (tuple(v * (0.5 + d / 2) / np.linalg.norm(v)), "shell"),
             (tuple(a["region_points"][2][0]), "outer")]
    return dict(points=a["points"], facets=a["facets"], h=h, facet_tags=a["facet_tags"], region_points=seeds)


def sphere_near_face(rel, h=0.25):
    d = rel * math.sqrt(12.0)
    base = builder.sphere_in_box(h, center=(0.0, 0.0, 0.0), radius=0.5)
    pts = np.array(base["points"], dtype=float)
    sph = np.unique([v for i in base["locked_facets"] for v in base["facets"][i][0]])
    shift = (-1.0 + d) - pts[sph, 2].min()
    pts[sph, 2] += shift
    return dict(points=pts, facets=base["facets"], h=h, facet_tags=base["facet_tags"],
                locked_facets=base["locked_facets"], region_points=[((0.9, 0.9, 0.9), "box"), ((0.0, 0.0, shift), "ball")])


def wedge(rel, h=0.25, *, angle=71.565, length=0.6, tilt=0.0):
    d = rel * math.sqrt(12.0)
    height = 0.6
    half = height / math.tan(math.radians(angle))
    p = _Points()
    f = _box(p, (0, 0, 0), (2, 2, 2)) + _box(p, (0.25, 0.25, 0.2), (1.75, 1.75, 0.4))
    y0, y1 = 1.0 - length / 2, 1.0 + length / 2
    z0, z1 = 0.4 + d, 0.4 + d + tilt
    A = lambda y, z: p((1.0, y, z))
    B = lambda y, z: p((1.0 - half, y, z + height))
    C = lambda y, z: p((1.0 + half, y, z + height))
    quads = [[A(y0, z0), A(y1, z1), B(y1, z1), B(y0, z0)], [A(y0, z0), C(y0, z0), C(y1, z1), A(y1, z1)],
             [B(y0, z0), B(y1, z1), C(y1, z1), C(y0, z0)]]
    f += [[[A(y0, z0), B(y0, z0), C(y0, z0)]], [[A(y1, z1), C(y1, z1), B(y1, z1)]]]
    f += [[[q[0], q[1], q[2]]] for q in quads] + [[[q[0], q[2], q[3]]] for q in quads] if tilt else [[q] for q in quads]
    zc = 0.4 + d + tilt / 2 + 0.6 * height
    return dict(points=np.array(p.xyz), facets=f, h=h,
                region_points=[((0.1, 0.1, 0.1), "air"), ((1.0, 1.0, 0.3), "slab"), ((1.0, 1.0, zc), "wedge")])


def box_on_box(rel=0.0, h=0.4):
    """A box standing on a larger box (no gap; ``rel`` is ignored): the small box's bottom lies inside
    the large box's top, one plane exactly, though doubles put its edges about 1.6e-16 from the
    large top's subfacets. A first version of the check counted those edges as a gap and refused
    the input; parts in one plane are now decided exactly and skipped."""
    p = _Points()
    f = _box(p, (0, 0, 0), (2, 2, 1)) + _box(p, (0.5, 0.5, 1), (1.5, 1.5, 2))
    return dict(points=np.array(p.xyz), facets=f, h=h,
                region_points=[((1.0, 1.0, 0.5), "base"), ((1.0, 1.0, 1.5), "top")])
