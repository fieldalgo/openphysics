# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Inputs for ``meshloom.generate3d``: curved primitives (spheres and z-axis cylinder vias)
and closed triangle surfaces (``triangle_surface``, at the end of this module).

Each builder returns a dict of keyword arguments for ``generate3d``: ``points``,
``facets``, ``facet_tags``, ``region_points`` and ``locked_facets``. The curved surfaces
are triangulated here, at a surface edge of about ``SURFACE_EDGE * h``. Their vertices
lie on the surface to rounding: a point is ``c + R q / |q|``, computed with +, -, *, /
and sqrt only, which IEEE 754 rounds correctly, so the points are the same on every
platform. Their triangles are listed in ``locked_facets``, so the mesher adds no point
on them (a chord midpoint would lie off the surface). The planar facets (box faces, the
via's end disks) stay open to refinement.

The triangulations are strictly Delaunay on their surfaces. The sphere is a class-I
geodesic subdivision of the icosahedron. The cylinder has rings rotated by half a
step, so no four points form a rectangle. Each triangle's diametral ball therefore
holds no other point of the surface, and boundary recovery finds every curved triangle
without adding a point. See the M7 design note.
"""

from __future__ import annotations

import math

import numpy as np

#: target surface edge over h for the curved surfaces (surface edges of about h, as the
#: baseline's MeshSizeMax = h gives its surface mesher)
SURFACE_EDGE = 1.0

_PHI = (1.0 + math.sqrt(5.0)) / 2.0
_ICO = [(0.0, 1.0, _PHI), (0.0, -1.0, _PHI), (0.0, 1.0, -_PHI), (0.0, -1.0, -_PHI),
        (1.0, _PHI, 0.0), (-1.0, _PHI, 0.0), (1.0, -_PHI, 0.0), (-1.0, -_PHI, 0.0),
        (_PHI, 0.0, 1.0), (-_PHI, 0.0, 1.0), (_PHI, 0.0, -1.0), (-_PHI, 0.0, -1.0)]
_ICO_EDGE = 2.0 / math.sqrt(_PHI * _PHI + 1.0)  # edge of the unit icosahedron, 1.0515


def _ico_faces():
    """The 20 faces of the icosahedron, as vertex index triples (edges have length 2)."""
    v = np.array(_ICO)
    faces = []
    for i in range(12):
        for j in range(i + 1, 12):
            if abs(np.sum((v[i] - v[j]) ** 2) - 4.0) > 1e-9:
                continue
            for k in range(j + 1, 12):
                if abs(np.sum((v[i] - v[k]) ** 2) - 4.0) < 1e-9 and abs(np.sum((v[j] - v[k]) ** 2) - 4.0) < 1e-9:
                    faces.append((i, j, k))
    assert len(faces) == 20
    return faces


def _check_size(h):
    if not (isinstance(h, (int, float, np.integer, np.floating)) and not isinstance(h, bool)
            and math.isfinite(h) and h > 0):
        raise ValueError(f"h must be a finite number > 0, got {h!r}")
    return float(h)


class _Points:
    """Points with bitwise identity by key: a point is computed once from its key."""

    def __init__(self):
        self.xyz: list[tuple[float, float, float]] = []
        self.index: dict = {}

    def add(self, key, make):
        i = self.index.get(key)
        if i is None:
            i = self.index[key] = len(self.xyz)
            self.xyz.append(make())
        return i


def _on_sphere(q, center, radius):
    # c + R q / |q|, component by component in a fixed order (no fused multiply-add)
    n = math.sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2])
    return tuple(center[a] + radius * (q[a] / n) for a in range(3))


def sphere_surface(pts: _Points, center, radius, h, tag):
    """Triangles (oriented outward) of a geodesic sphere; returns (triangles, frequency)."""
    n = max(1, math.ceil(_ICO_EDGE * radius / (SURFACE_EDGE * h)))
    return _sphere_tris(pts, center, radius, n, tag), n


def _orient_out(pts, tris, center):
    out = []
    for t in tris:
        x = [np.array(pts.xyz[i]) for i in t]
        nrm = np.cross(x[1] - x[0], x[2] - x[0])
        out.append(t if np.dot(nrm, x[0] + x[1] + x[2] - 3 * np.array(center)) > 0 else (t[0], t[2], t[1]))
    return out


def _circle(k, half):
    """Unit directions of a circle: an octagon with edges split in k, centrally projected;
    ``half`` takes the midpoints of those pieces instead (a ring rotated by half a step)."""
    s = math.sqrt(0.5)
    octa = [(1.0, 0.0), (s, s), (0.0, 1.0), (-s, s), (-1.0, 0.0), (-s, -s), (0.0, -1.0), (s, -s)]
    out = []
    for e in range(8):
        (x0, y0), (x1, y1) = octa[e], octa[(e + 1) % 8]
        for j in range(k):
            t2 = 2 * j + (1 if half else 0)  # position in halves of a piece
            x = ((2 * k - t2) * x0 + t2 * x1) / (2 * k)
            y = ((2 * k - t2) * y0 + t2 * y1) / (2 * k)
            r = math.sqrt(x * x + y * y)
            out.append((x / r, y / r))
    return out


def via_in_slab(h, *, slab=((-1.0, -1.0, 0.0), (1.0, 1.0, 1.0)), radius=0.3, axis=(0.0, 0.0),
                names=("slab", "via")):
    """A z-axis cylinder via of ``radius`` at ``axis`` through the box ``slab``: two
    regions, the via's side locked (C4: r = 0.3 through [-1,1]^2 x [0,1])."""
    h = _check_size(h)
    (x0, y0, z0), (x1, y1, z1) = slab
    ax, ay = axis
    if not (x0 < ax - radius and ax + radius < x1 and y0 < ay - radius and ay + radius < y1 and z0 < z1):
        raise ValueError("the via must lie inside the slab")
    k = max(1, math.ceil(2 * math.pi * radius / (8 * SURFACE_EDGE * h)))
    m = 8 * k
    chord = 2 * math.pi * radius / m
    layers = max(1, round((z1 - z0) / (math.sqrt(3.0) / 2.0 * chord)))
    pts = _Points()
    rings = []
    for j in range(layers + 1):
        z = z0 + (z1 - z0) * j / layers if j < layers else z1
        dirs = _circle(k, j % 2 == 1)
        rings.append([pts.add(("ring", j, i), lambda d=d, z=z: (ax + radius * d[0], ay + radius * d[1], z))
                      for i, d in enumerate(dirs)])
    side = []
    for j in range(layers):
        lo, hi = rings[j], rings[j + 1]
        # parameters in halves of a step: even rings at 2i, odd rings at 2i + 1
        plo = [2 * i + (j % 2) for i in range(m)]
        phi = [2 * i + ((j + 1) % 2) for i in range(m)]
        for i in range(m):
            a, b = lo[i], lo[(i + 1) % m]
            if phi[i] > plo[i]:   # hi[i] lies between lo[i] and lo[i+1]
                side += [(a, b, hi[i]), (hi[i], b, hi[(i + 1) % m])]
            else:                 # hi[i+1] lies between lo[i] and lo[i+1]
                side += [(a, b, hi[(i + 1) % m]), (hi[i], a, hi[(i + 1) % m])]
    corners = {}
    for cx in (0, 1):
        for cy in (0, 1):
            for cz in (0, 1):
                corners[(cx, cy, cz)] = pts.add(("box", cx, cy, cz), lambda c=(cx, cy, cz): (
                    (x0, x1)[c[0]], (y0, y1)[c[1]], (z0, z1)[c[2]]))
    c = corners
    facets, tags, locked = [], [], []
    facets.append([[c[0, 0, 0], c[0, 1, 0], c[1, 1, 0], c[1, 0, 0]], rings[0][::-1]])
    tags.append("bottom")
    facets.append([[c[0, 0, 1], c[1, 0, 1], c[1, 1, 1], c[0, 1, 1]], rings[-1]])
    tags.append("top")
    facets += [[[c[0, 0, 0], c[1, 0, 0], c[1, 0, 1], c[0, 0, 1]]], [[c[1, 0, 0], c[1, 1, 0], c[1, 1, 1], c[1, 0, 1]]],
               [[c[1, 1, 0], c[0, 1, 0], c[0, 1, 1], c[1, 1, 1]]], [[c[0, 1, 0], c[0, 0, 0], c[0, 0, 1], c[0, 1, 1]]]]
    tags += ["y0", "x1", "y1", "x0"]
    facets.append([rings[0][::-1]])
    tags.append("via_bottom")
    facets.append([rings[-1]])
    tags.append("via_top")
    for t in side:
        locked.append(len(facets))
        facets.append([list(t)])
        tags.append("via_side")
    zc = 0.5 * (z0 + z1)
    seeds = [((ax, ay, zc), names[1]), ((x0 + 0.5 * (ax - radius - x0), y0 + 0.5 * (ay - radius - y0), zc), names[0])]
    return {"points": np.array(pts.xyz), "facets": facets, "facet_tags": tags, "region_points": seeds,
            "locked_facets": locked}


def _add_sphere(pts, facets, tags, locked, center, radius, h, tag):
    tris, _ = sphere_surface(pts, center, radius, h, tag)
    for t in tris:
        locked.append(len(facets))
        facets.append([list(t)])
        tags.append(tag)


def sphere(h, *, center=(0.0, 0.0, 0.0), radius=1.0, name="ball"):
    """A ball (C1: the unit sphere): one region, its surface locked."""
    h = _check_size(h)
    pts, facets, tags, locked = _Points(), [], [], []
    _add_sphere(pts, facets, tags, locked, center, radius, h, "sphere")
    return {"points": np.array(pts.xyz), "facets": facets, "facet_tags": tags,
            "region_points": [(tuple(center), name)], "locked_facets": locked}


def nested_spheres(h, *, center=(0.0, 0.0, 0.0), radii=(0.5, 0.75, 1.0), names=(None, "inner", "outer")):
    """Concentric spheres (C11: a = 0.5, b = 0.75, c = 1). ``names`` names the ball inside
    the first sphere and each shell; None leaves it a hole (C11's inner conductor)."""
    h = _check_size(h)
    if list(radii) != sorted(radii) or len(set(radii)) != len(radii) or radii[0] <= 0:
        raise ValueError("radii must be positive and increasing")
    if len(names) != len(radii):
        raise ValueError("one name per sphere: the ball inside the first, then each shell")
    pts, facets, tags, locked = _Points(), [], [], []
    for i, r in enumerate(radii):
        _add_sphere(pts, facets, tags, locked, center, r, h, f"sphere{i}")
    seeds = [((center[0], center[1], center[2]), names[0])]
    for i in range(1, len(radii)):
        # each shell's seed on the ray through an icosahedron vertex, a vertex of every
        # sphere whatever its frequency: the shell's two surfaces cross that ray at exactly
        # their radii, so the midpoint lies inside however thin the shell (on +x, between
        # vertices, a shell thinner than the facets' sagitta left the seed outside)
        rm = 0.5 * (radii[i - 1] + radii[i])
        seeds.append((_on_sphere(_ICO[8], center, rm), names[i]))
    return {"points": np.array(pts.xyz), "facets": facets, "facet_tags": tags, "region_points": seeds,
            "locked_facets": locked}


def sphere_in_box(h, *, box=((-1.0, -1.0, -1.0), (1.0, 1.0, 1.0)), center=(0.0, 0.0, 0.0), radius=0.5,
                  names=("box", "ball")):
    """A ball inside a box (C5: r = 0.5 inside [-1,1]^3): two regions, the sphere locked."""
    h = _check_size(h)
    (x0, y0, z0), (x1, y1, z1) = box
    if not all(lo < center[a] - radius and center[a] + radius < hi
               for a, (lo, hi) in enumerate(((x0, x1), (y0, y1), (z0, z1)))):
        raise ValueError("the sphere must lie inside the box")
    pts, facets, tags, locked = _Points(), [], [], []
    c = {}
    for cx in (0, 1):
        for cy in (0, 1):
            for cz in (0, 1):
                c[(cx, cy, cz)] = pts.add(("box", cx, cy, cz), lambda k=(cx, cy, cz): (
                    (x0, x1)[k[0]], (y0, y1)[k[1]], (z0, z1)[k[2]]))
    for loop, tag in (([c[0, 0, 0], c[0, 1, 0], c[1, 1, 0], c[1, 0, 0]], "z0"),
                      ([c[0, 0, 1], c[1, 0, 1], c[1, 1, 1], c[0, 1, 1]], "z1"),
                      ([c[0, 0, 0], c[1, 0, 0], c[1, 0, 1], c[0, 0, 1]], "y0"),
                      ([c[1, 1, 0], c[0, 1, 0], c[0, 1, 1], c[1, 1, 1]], "y1"),
                      ([c[0, 1, 0], c[0, 0, 0], c[0, 0, 1], c[0, 1, 1]], "x0"),
                      ([c[1, 0, 0], c[1, 1, 0], c[1, 1, 1], c[1, 0, 1]], "x1")):
        facets.append([loop])
        tags.append(tag)
    _add_sphere(pts, facets, tags, locked, center, radius, h, "sphere")
    corner = (x0 + 0.5 * (center[0] - radius - x0), y0 + 0.5 * (center[1] - radius - y0),
              z0 + 0.5 * (center[2] - radius - z0))
    seeds = [(corner, names[0]), (tuple(center), names[1])]
    return {"points": np.array(pts.xyz), "facets": facets, "facet_tags": tags, "region_points": seeds,
            "locked_facets": locked}



def _check_positive(name, value):
    if not (isinstance(value, (int, float, np.integer, np.floating)) and not isinstance(value, bool)
            and math.isfinite(value) and value > 0):
        raise ValueError(f"{name} must be a finite number > 0, got {value!r}")
    return float(value)


def sphere_frequency(radius, h):
    """The geodesic frequency the builders use for a sphere of ``radius`` at size ``h``:
    each icosahedron edge is split in this many pieces, so the sphere has
    10 n^2 + 2 points and 20 n^2 triangles, with edges of about ``SURFACE_EDGE * h``."""
    radius, h = _check_positive("radius", radius), _check_size(h)
    return max(1, math.ceil(_ICO_EDGE * radius / (SURFACE_EDGE * h)))


def circle_segments(radius, h):
    """The number of points per ring the builders use for a z-axis cylinder of ``radius``
    at size ``h``: a multiple of 8 (an octagon with each edge split in k), with chords of
    about ``SURFACE_EDGE * h``."""
    radius, h = _check_positive("radius", radius), _check_size(h)
    return 8 * max(1, math.ceil(2 * math.pi * radius / (8 * SURFACE_EDGE * h)))


def sphere_patch(center, radius, h=None, *, frequency=None):
    """A sphere's surface, to combine with other facets (request R1 of the geometry engine).

    Returns ``points`` (n x 3), ``triangles`` (m x 3 point indices, oriented outward) and
    ``frequency``. The frequency is ``frequency`` when given, else ``sphere_frequency(radius,
    h)``. The points and triangles are those of ``sphere`` for the same arguments, bit for
    bit: every point is computed from its key with +, -, *, / and sqrt only (the same on
    every platform) and lies on the sphere to rounding, and the triangulation is strictly
    Delaunay on the surface. Pass the triangles to ``generate3d`` as one facet each and list
    them in ``locked_facets``, as the builders do: refinement adds no point on them.
    """
    center = tuple(float(c) for c in center)
    if len(center) != 3 or not all(math.isfinite(c) for c in center):
        raise ValueError("center must be 3 finite coordinates")
    radius = _check_positive("radius", radius)
    if frequency is None:
        if h is None:
            raise ValueError("give h or frequency")
        frequency = sphere_frequency(radius, h)
    elif isinstance(frequency, bool) or not isinstance(frequency, (int, np.integer)) or frequency < 1:
        raise ValueError(f"frequency must be an integer >= 1, got {frequency!r}")
    pts = _Points()
    n = int(frequency)
    tris = _sphere_tris(pts, center, radius, n, "sphere")
    return {"points": np.array(pts.xyz), "triangles": np.array(tris, dtype=np.int64).reshape(-1, 3), "frequency": n}


def _sphere_tris(pts, center, radius, n, tag):
    tris = []
    for a, b, c in _ico_faces():

        def point(u, v, a=a, b=b, c=c):
            # barycentric weights n - u - v, u, v on the face's vertices a, b, c
            weights = {}
            for vert, w in ((a, n - u - v), (b, u), (c, v)):
                if w:
                    weights[vert] = weights.get(vert, 0) + w
            key = (tag, tuple(sorted(weights.items())))

            def make():
                q = [0.0, 0.0, 0.0]
                for vert, w in sorted(weights.items()):  # one fixed order for every face
                    for ax in range(3):
                        q[ax] += w * _ICO[vert][ax]
                return _on_sphere([x / n for x in q], center, radius)
            return pts.add(key, make)

        for u in range(n):
            for v in range(n - u):
                tris.append((point(u, v), point(u + 1, v), point(u, v + 1)))
                if u + v < n - 1:
                    tris.append((point(u + 1, v), point(u + 1, v + 1), point(u, v + 1)))
    return _orient_out(pts, tris, center)


#: a cylinder interval between two required ring heights is at least this many ring
#: spacings (sqrt 3 / 2 chords) high, the smallest `via_in_slab` gives (it rounds the
#: interval to whole spacings, and a half rounds up to one)
_MIN_INTERVAL = 0.5


def cylinder_side(center_xy, radius, z_levels, h=None, *, segments=None):
    """The side of a z-axis cylinder with rings at given heights, to combine with other
    facets (request R1 of the geometry engine).

    ``z_levels`` (at least two, increasing) are the heights that must be rings, such as the
    cylinder's ends and the layer planes it crosses; between two of them the rings are
    spaced evenly at about sqrt 3 / 2 of a chord. ``segments`` (points per ring, a multiple
    of 8) is ``circle_segments(radius, h)`` when not given; it is then raised, in steps of
    8, until every interval is at least half a ring spacing high, so a thin layer does not
    make flat triangles. Returns ``points`` (n x 3), ``triangles`` (m x 3 point indices,
    oriented outward), ``rings`` (for each height of ``z_levels``, its points in
    counter-clockwise order seen from +z, the loop for a planar facet there; reverse it
    for a facet facing -z) and ``segments``.

    With two heights the side is that of ``via_in_slab`` for the same size, bit for bit.
    Every point is c + R d with d a unit direction computed with +, -, *, / and sqrt only,
    and z is the given height or an even step between two, so the points are the same on
    every platform; consecutive rings are rotated by half a step, so the triangulation is
    strictly Delaunay on the surface. List the triangles in ``locked_facets``.
    """
    cx, cy = (float(c) for c in center_xy)
    if not (math.isfinite(cx) and math.isfinite(cy)):
        raise ValueError("center_xy must be 2 finite coordinates")
    radius = _check_positive("radius", radius)
    levels = [float(z) for z in z_levels]
    if len(levels) < 2 or not all(math.isfinite(z) for z in levels) or any(b <= a for a, b in zip(levels, levels[1:])):
        raise ValueError("z_levels must be at least two finite, strictly increasing heights")
    if segments is None:
        if h is None:
            raise ValueError("give h or segments")
        m = circle_segments(radius, h)
        dz_min = min(b - a for a, b in zip(levels, levels[1:]))
        while dz_min / (math.sqrt(3.0) / 2.0 * (2 * math.pi * radius / m)) < _MIN_INTERVAL:
            m += 8
    else:
        if isinstance(segments, bool) or not isinstance(segments, (int, np.integer)) or segments < 8 or segments % 8:
            raise ValueError(f"segments must be a positive multiple of 8, got {segments!r}")
        m = int(segments)
    k = m // 8
    chord = 2 * math.pi * radius / m
    pts = _Points()
    rings, ring_of_level = [], []
    j = 0
    for li, (z0, z1) in enumerate(zip(levels, levels[1:])):
        layers = max(1, round((z1 - z0) / (math.sqrt(3.0) / 2.0 * chord)))
        if li == 0:
            ring_of_level.append(0)
        for s in range(0 if li == 0 else 1, layers + 1):
            z = z0 + (z1 - z0) * s / layers if s < layers else z1
            dirs = _circle(k, j % 2 == 1)
            rings.append([pts.add(("ring", j, i), lambda d=d, z=z: (cx + radius * d[0], cy + radius * d[1], z))
                          for i, d in enumerate(dirs)])
            j += 1
        ring_of_level.append(j - 1)
    side = []
    for j in range(len(rings) - 1):
        lo, hi = rings[j], rings[j + 1]
        plo = [2 * i + (j % 2) for i in range(m)]
        phi = [2 * i + ((j + 1) % 2) for i in range(m)]
        for i in range(m):
            a, b = lo[i], lo[(i + 1) % m]
            if phi[i] > plo[i]:
                side += [(a, b, hi[i]), (hi[i], b, hi[(i + 1) % m])]
            else:
                side += [(a, b, hi[(i + 1) % m]), (hi[i], a, hi[(i + 1) % m])]
    return {"points": np.array(pts.xyz), "triangles": np.array(side, dtype=np.int64).reshape(-1, 3),
            "rings": [np.array(rings[r], dtype=np.int64) for r in ring_of_level], "segments": m}


def triangle_surface(points, triangles, *, tags=None, region_points=None):
    """A closed triangle surface (an STL-like input) with its planar parts as polygons.

    ``points`` (n x 3) and ``triangles`` (m x 3 point indices) give the surface; ``tags``
    names each triangle (default ``"surface"`` for all), and ``region_points`` is passed
    through to ``generate3d``. Two triangles that share an edge, carry the same tag, lie
    exactly in one plane (exact ``orient3d`` = 0 on the doubles, no tolerance) and are
    the only two triangles on that edge are joined, and every joined patch becomes one
    facet: its outer boundary loop first, then its holes. A patch is left as triangles
    when its boundary passes through a vertex twice, or when a vertex inside it belongs
    to a triangle outside it. Degenerate (collinear) triangles are never joined. Points
    that no facet uses any more (vertices inside a patch) are dropped and the rest
    renumbered in order. Returns ``points``, ``facets`` and ``facet_tags`` (plus
    ``region_points`` when given), the keyword arguments of ``generate3d``, unlocked.

    Every triangle edge given as a facet edge is a segment that refinement must keep;
    joining a plane's triangles removes those inside it, with the small in-plane angles
    between them. The output therefore no longer keeps every input vertex or tiles each
    input triangle by its own boundary faces: do not use it where a check needs those
    (the C14 runs of the 3D plan, V20, V36 and V37). A float32 STL's slanted faces are
    rarely exactly planar in doubles and stay triangles; axis-aligned faces join.
    """
    from . import _core

    pts = np.ascontiguousarray(points, dtype=float)
    tri = np.asarray(triangles)
    if pts.ndim != 2 or pts.shape[1] != 3 or not np.isfinite(pts).all():
        raise ValueError("points must be a finite (n, 3) array")
    if tri.ndim != 2 or tri.shape[1] != 3 or (len(tri) and not np.issubdtype(tri.dtype, np.integer)):
        raise ValueError("triangles must be an (m, 3) array of point indices")
    tri = tri.astype(np.int64)
    if len(tri) == 0:
        raise ValueError("triangles is empty")
    if tri.min() < 0 or tri.max() >= len(pts):
        raise ValueError(f"triangles holds point indices in [0, {len(pts)})")
    if np.any((tri[:, 0] == tri[:, 1]) | (tri[:, 1] == tri[:, 2]) | (tri[:, 0] == tri[:, 2])):
        raise ValueError("a triangle repeats a point index")
    m = len(tri)
    if tags is None:
        tag = ["surface"] * m
    else:
        tag = list(tags)
        if len(tag) != m or not all(isinstance(t, str) and t for t in tag):
            raise ValueError(f"tags must be {m} non-empty strings, one per triangle")

    # collinear triangles: every projection of the normal is exactly zero
    x = pts[tri]
    flat = np.ones(m, dtype=bool)
    for axis in range(3):
        flat &= _core.predicate_signs("orient2d_proj", x, axis=axis) == 0

    edges: dict[tuple[int, int], list[int]] = {}
    for f, (a, b, c) in enumerate(tri.tolist()):
        for u, v in ((a, b), (b, c), (c, a)):
            edges.setdefault((u, v) if u < v else (v, u), []).append(f)

    parent = list(range(m))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    pairs = [(fs[0], fs[1], e) for e, fs in edges.items()
             if len(fs) == 2 and tag[fs[0]] == tag[fs[1]] and not flat[fs[0]] and not flat[fs[1]]]
    if pairs:
        quad = np.empty((len(pairs), 4, 3))
        for k, (f, g, e) in enumerate(pairs):
            far = next(v for v in tri[g].tolist() if v not in e)
            quad[k, :3] = pts[tri[f]]
            quad[k, 3] = pts[far]
        same = _core.predicate_signs("orient3d", quad) == 0
        for (f, g, _), s in zip(pairs, same):
            if s:
                parent[find(f)] = find(g)

    groups: dict[int, list[int]] = {}
    for f in range(m):
        groups.setdefault(find(f), []).append(f)

    facets, facet_tags = [], []
    for members in sorted(groups.values()):
        loops = _patch_loops(tri, members, edges, pts) if len(members) > 1 else None
        if loops is None:
            for f in members:
                facets.append([tri[f].tolist()])
                facet_tags.append(tag[f])
        else:
            facets.append(loops)
            facet_tags.append(tag[members[0]])

    used = sorted({v for fc in facets for loop in fc for v in loop})
    new = {v: i for i, v in enumerate(used)}
    out = {"points": pts[used], "facets": [[[new[v] for v in loop] for loop in fc] for fc in facets],
           "facet_tags": facet_tags}
    if region_points is not None:
        out["region_points"] = region_points
    return out


def _patch_loops(tri, members, edges, pts):
    """The boundary loops of a planar patch of triangles, outer first; None when the
    boundary passes through a vertex twice or a vertex inside the patch is used outside."""
    inside = set(members)
    count: dict[tuple[int, int], int] = {}
    for f in members:
        a, b, c = tri[f].tolist()
        for u, v in ((a, b), (b, c), (c, a)):
            e = (u, v) if u < v else (v, u)
            count[e] = count.get(e, 0) + 1
    nbr: dict[int, list[int]] = {}
    for (u, v), n in count.items():
        if n == 1:
            nbr.setdefault(u, []).append(v)
            nbr.setdefault(v, []).append(u)
    if any(len(w) != 2 for w in nbr.values()):
        return None
    verts = {v for f in members for v in tri[f].tolist()}
    interior = verts - nbr.keys()
    if interior:
        for e, fs in edges.items():
            if (e[0] in interior or e[1] in interior) and any(f not in inside for f in fs):
                return None
    loops, seen = [], set()
    for start in sorted(nbr):
        if start in seen:
            continue
        loop, prev, cur = [start], None, start
        seen.add(start)
        while True:
            a, b = nbr[cur]
            nxt = a if a != prev else b
            if nxt == start:
                break
            loop.append(nxt)
            seen.add(nxt)
            prev, cur = cur, nxt
        loops.append(loop)
    # outer loop: the largest area, projected along the plane normal's largest component
    p = pts[tri[members[0]]]
    axis = int(np.argmax(np.abs(np.cross(p[1] - p[0], p[2] - p[0]))))
    keep = [i for i in range(3) if i != axis]

    def area(loop):
        q = pts[loop][:, keep]
        return abs(np.dot(q[:, 0], np.roll(q[:, 1], -1)) - np.dot(q[:, 1], np.roll(q[:, 0], -1))) / 2

    loops.sort(key=area, reverse=True)
    return loops
