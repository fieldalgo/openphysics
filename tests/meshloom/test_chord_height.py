# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""meshloom.builder's chord height: curved surfaces sampled to a largest surface-to-triangle distance.

Cases: S the unit sphere, Y a via of radius 0.3 through the slab [-1, 1]^2 x [0, 1], R a torus of radii 1
and 0.3, all at h = 0.2. Checks the deviation (K1), the O(chord height) convergence of the volume and the
area (K2), the nodes on the surface (K3), validity, the quality floors and the CAD cases' floor on V / h^3 (K4),
that the default output is unchanged (K6) and the refusals (K7). See
docs/packages/meshloom/overview.md, "Curved surfaces to a chord height".
"""
import functools
import hashlib
import json
import math
from fractions import Fraction

import numpy as np
import pytest

import meshloom
from meshloom import builder

pytestmark = pytest.mark.skipif(not meshloom.kernel_available(), reason="meshloom kernel not built")

H = 0.2
CASES = {
    "S": (lambda d: builder.sphere(H, chord_height=d), "sphere", 4 * math.pi / 3, 4 * math.pi, None),
    "Y": (lambda d: builder.via_in_slab(H, radius=0.3, chord_height=d), "via_side", math.pi * 0.09,
          2 * math.pi * 0.3, "via"),
    "R": (lambda d: builder.torus(H, major_radius=1.0, minor_radius=0.3, chord_height=d), "torus",
          2 * math.pi ** 2 * 0.09, 4 * math.pi ** 2 * 0.3, None),
}
DELTAS = (4e-3, 2e-3, 1e-3, 5e-4)


def _distance(case, x):
    """Distance from the case's curved surface, from the float coordinates (exact enough at these sizes:
    the measure is ~1e-3, its rounding ~1e-16)."""
    if case == "S":
        return np.abs(np.linalg.norm(x, axis=1) - 1.0)
    if case == "Y":
        return np.abs(np.linalg.norm(x[:, :2], axis=1) - 0.3)
    return np.abs(np.hypot(np.linalg.norm(x[:, :2], axis=1) - 1.0, x[:, 2]) - 0.3)


def _deviation(case, nodes, tris):
    p = nodes[tris]
    probes = np.concatenate([p.mean(1), 0.5 * (p[:, 0] + p[:, 1]), 0.5 * (p[:, 1] + p[:, 2]),
                             0.5 * (p[:, 2] + p[:, 0])])
    return float(_distance(case, probes).max())


def _volumes(nodes, tets):
    p = nodes[tets]
    return np.einsum("ij,ij->i", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0])) / 6


def _quality(nodes, tets):
    """The plan's radius ratio q = 3 r_in / R and the smallest dihedral angle (degrees) of each tetrahedron."""
    p = nodes[tets]
    a, b, c = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]
    v6 = np.einsum("ij,ij->i", a, np.cross(b, c))
    faces = ((1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1))                   # outward for v6 > 0
    normals = [np.cross(p[:, j] - p[:, i], p[:, k] - p[:, i]) for i, j, k in faces]
    area2 = sum(np.linalg.norm(n, axis=1) for n in normals)
    r_in = v6 / area2
    la, lb, lc = (a * a).sum(1), (b * b).sum(1), (c * c).sum(1)
    big_r = np.linalg.norm(la[:, None] * np.cross(b, c) + lb[:, None] * np.cross(c, a) + lc[:, None] * np.cross(a, b),
                           axis=1) / (2 * v6)
    unit = [n / np.linalg.norm(n, axis=1)[:, None] for n in normals]   # outward face normals
    cos = [-(unit[i] * unit[j]).sum(1) for i in range(4) for j in range(i + 1, 4)]
    theta = np.degrees(np.arccos(np.clip(np.max(cos, axis=0), -1.0, 1.0)))
    return 3 * r_in / big_r, theta


@functools.lru_cache(maxsize=None)
def _built(case, delta):
    """The builder's keywords of a case, built once per chord height; the tests only read them."""
    return CASES[case][0](delta)


_MESHES = {}


def _mesh(case, delta):
    if (case, delta) not in _MESHES:
        kw = _built(case, delta)
        _MESHES[case, delta] = (kw, meshloom.generate3d(h=H, **kw))
    return _MESHES[case, delta]


def _errors(case, delta):
    kw, m = _mesh(case, delta)
    _, tag, volume, area, region = CASES[case]
    vol = _volumes(m["nodes"], m["tetrahedra"])
    if region:
        vol = vol[m["regions"] == m["region_names"].index(region)]
    tris = np.asarray(m["facet_faces_by_tag"][tag])
    p = m["nodes"][tris]
    a = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1).sum()
    return abs(vol.sum() - volume) / volume, abs(a - area) / area


@pytest.mark.parametrize("delta", DELTAS)
@pytest.mark.parametrize("case", "SYR")
def test_k1_k4_deviation_within_the_chord_height_and_a_valid_mesh(case, delta):
    kw, m = _mesh(case, delta)
    tris = np.asarray(m["facet_faces_by_tag"][CASES[case][1]])
    assert _deviation(case, m["nodes"], tris) <= delta
    vol = _volumes(m["nodes"], m["tetrahedra"])
    assert (vol > 0).all()                                            # no inverted tetrahedron (float check)
    field = kw.get("h_field")
    hloc = field(m["nodes"][m["tetrahedra"]].mean(axis=1)) if field is not None else H
    assert (vol / hloc ** 3).min() >= 1e-6                             # the CAD cases' K2 floor
    q, theta = _quality(m["nodes"], m["tetrahedra"])
    assert q.mean() >= 0.80 and q.min() >= 0.30 and theta.min() >= 15.0, (q.mean(), q.min(), theta.min())  # V9


@pytest.mark.parametrize("case", "SYR")
def test_k2_volume_and_area_errors_fall_as_the_chord_height(case):
    e = np.array([_errors(case, d) for d in DELTAS])
    for column in (0, 1):
        slope = np.polyfit(np.log(DELTAS), np.log(e[:, column]), 1)[0]
        assert 0.85 <= slope <= 1.15, (case, column, slope, e[:, column])


@pytest.mark.parametrize("case", "SYR")
def test_k3_curved_nodes_lie_on_the_surface(case):
    kw, m = _mesh(case, 1e-3)
    on = np.unique(np.asarray(m["facet_faces_by_tag"][CASES[case][1]]))
    worst = Fraction(0)
    for x, y, z in m["nodes"][on].tolist():
        x, y, z = Fraction(x), Fraction(y), Fraction(z)
        if case == "S":                                                 # V5: |p^2 - R^2| / (2 R (|c| + R))
            worst = max(worst, abs(x * x + y * y + z * z - 1) / 2)
        elif case == "Y":
            worst = max(worst, abs(x * x + y * y - Fraction(9, 100)) / (2 * Fraction(9, 100)))
        else:                                                           # (rho - R)^2 + z^2 against r^2, in floats
            rho = math.sqrt(float(x * x + y * y))
            worst = max(worst, Fraction(abs(math.hypot(rho - 1.0, float(z)) - 0.3)))
    bound = 1e-15 if case in "SY" else 1e-14 * 1.3
    assert float(worst) <= bound


def test_k3_torus_points_in_exact_arithmetic_are_on_the_surface():
    patch = builder.torus_patch((0.0, 0.0, 0.0), 1.0, 0.3, 0.2, chord_height=1e-3)
    from decimal import Decimal, getcontext
    getcontext().prec = 50
    worst = Decimal(0)
    for x, y, z in patch["points"].tolist():
        x, y, z = (Decimal(Fraction(v).numerator) / Decimal(Fraction(v).denominator) for v in (x, y, z))
        d = abs((((x * x + y * y).sqrt() - 1) ** 2 + z * z).sqrt() - Decimal("0.3"))
        worst = max(worst, d)
    assert worst <= Decimal("1.3e-14")


def test_counts_grow_with_smaller_chord_heights_and_never_coarser_than_h():
    assert builder.sphere_frequency(1.0, 0.2) <= builder.sphere_frequency(1.0, 0.2, chord_height=4e-3)
    assert builder.sphere_frequency(1.0, 0.01, chord_height=0.5) == builder.sphere_frequency(1.0, 0.01)
    freqs = [builder.sphere_frequency(1.0, 0.2, chord_height=d) for d in DELTAS]
    segs = [builder.circle_segments(0.3, 0.2, chord_height=d) for d in DELTAS]
    counts = [builder.torus_patch((0, 0, 0), 1.0, 0.3, 0.2, chord_height=d)["counts"] for d in DELTAS]
    assert freqs == sorted(freqs) and segs == sorted(segs) and all(s % 8 == 0 for s in segs)
    assert counts == sorted(counts) and all(c % 8 == 0 for pair in counts for c in pair)


def test_grading_field_is_returned_only_when_the_surface_is_finer_than_h():
    assert "h_field" not in builder.sphere(0.2)
    assert "h_field" not in builder.sphere(0.2, chord_height=0.9)        # h's sampling already holds it
    kw = _built("S", 1e-3)
    f = kw["h_field"]
    near, far = f(np.array([[1.0, 0.0, 0.0]])), f(np.array([[0.0, 0.0, 0.0]]))
    assert near[0] < 0.2 and far[0] == 0.2
    # closed form: sqrt(6)/4 of the surface edge (a regular tetrahedron's circumradius) plus 0.3 per unit distance
    assert f(np.array([[0.9, 0.0, 0.0]]))[0] == pytest.approx(min(0.2, math.sqrt(6) / 4 * f.surface_edge + 0.3 * 0.1))
    assert near[0] == pytest.approx(math.sqrt(6) / 4 * f.surface_edge)


def _digest(kw):
    h = hashlib.sha256()
    for key in sorted(kw):
        value = kw[key]
        h.update(key.encode() + json.dumps(value if not isinstance(value, np.ndarray) else value.tolist(),
                                          default=lambda x: x.tolist() if hasattr(x, "tolist") else str(x)).encode())
    return h.hexdigest()


# K6: the builders' output without chord_height, recorded on the base before this change (C1, C4, C5, C11 at
# h = 0.1); the points are computed with +, -, *, / and sqrt only, so the digests hold on every platform.
BASE = {"C1": (builder.sphere, "94e8baea27184cd2171934e4cdef4d0732bee7b7b90e7275f3363184a633a4bd"),
        "C4": (builder.via_in_slab, "7fb1d50e1bd421598ed051936695042757ad2757c0024e9feb9e980ccca864e3"),
        "C5": (builder.sphere_in_box, "586ef80608e12e609da073d17073ce64486d1731525d43bd499663351c6a41c1"),
        "C11": (builder.nested_spheres, "b3587ede53812430f223887e89c8e4da21dc9f869f1b0def310fba6454e6ac49")}


@pytest.mark.parametrize("case", sorted(BASE))
def test_k6_default_output_is_unchanged(case):
    make, digest = BASE[case]
    assert _digest(make(0.1)) == digest
    assert _digest(make(0.1, chord_height=None)) == digest


def test_torus_without_chord_height_is_unchanged():
    """Recorded before the torus ring-spacing raise, which applies only with chord_height."""
    digest = "61ace364fe2e9093cafef30ccc4ffa39ac4b2f0bf6d189dbcf86793c5f95f4a4"
    assert _digest(builder.torus(0.2)) == digest and _digest(builder.torus(0.2, chord_height=None)) == digest
    assert builder.torus_patch((0, 0, 0), 1.0, 0.3, 0.2)["counts"] == (48, 16)


@pytest.mark.parametrize("call, error, words", [
    (lambda: builder.sphere(0.2, chord_height=0.0), ValueError, "chord_height"),
    (lambda: builder.sphere(0.2, chord_height=-1e-3), ValueError, "chord_height"),
    (lambda: builder.sphere(0.2, chord_height=float("nan")), ValueError, "chord_height"),
    (lambda: builder.sphere(0.2, chord_height=float("inf")), ValueError, "chord_height"),
    (lambda: builder.sphere(0.2, chord_height=True), ValueError, "chord_height"),
    (lambda: builder.sphere(0.2, chord_height="1e-3"), TypeError, "chord_height"),
    (lambda: builder.sphere(0.2, chord_height=1.0), ValueError, "below the radius"),
    (lambda: builder.via_in_slab(0.2, chord_height=0.3), ValueError, "below the radius"),
    (lambda: builder.torus(0.2, chord_height=0.3), ValueError, "below the minor radius"),
    (lambda: builder.nested_spheres(0.2, chord_height=0.5), ValueError, "below the smallest radius"),
    (lambda: builder.torus(0.2, major_radius=0.3, minor_radius=0.3), ValueError, "minor_radius"),
    (lambda: builder.torus(0.2, major_radius=1.0, minor_radius=-0.3), ValueError, "minor_radius"),
    (lambda: builder.torus_patch((0, 0, float("nan")), 1.0, 0.3, 0.2), ValueError, "center"),
    (lambda: builder.torus_patch((0, 0, 0), 1.0, 0.3, counts=(12, 8)), ValueError, "counts"),
    (lambda: builder.torus_patch((0, 0, 0), 1.0, 0.3, counts=(8, 8), chord_height=1e-3), ValueError, "not both"),
    (lambda: builder.sphere_patch((0, 0, 0), 1.0, frequency=3, chord_height=1e-3), ValueError, "not both"),
    (lambda: builder.cylinder_side((0, 0), 0.3, [0, 1], segments=8, chord_height=1e-3), ValueError, "not both"),
    (lambda: builder.sphere(0.2, chord_height=1e-9), ValueError, "MAX_SURFACE_POINTS"),
    (lambda: builder.torus(0.2, chord_height=1e-9), ValueError, "MAX_SURFACE_POINTS"),
])
def test_k7_refusals(call, error, words):
    with pytest.raises(error, match=words):
        call()


def test_patches_equal_the_builders_surfaces():
    s = builder.sphere_patch((0.0, 0.0, 0.0), 1.0, 0.2, chord_height=1e-3)
    kw = _built("S", 1e-3)
    assert s["frequency"] == builder.sphere_frequency(1.0, 0.2, chord_height=1e-3)
    assert np.array_equal(s["points"], kw["points"])
    t = builder.torus_patch((0.0, 0.0, 0.0), 1.0, 0.3, 0.2, chord_height=1e-3)
    assert np.array_equal(t["points"], _built("R", 1e-3)["points"])


def test_circumradius_per_edge_is_the_regular_tetrahedron_ratio_in_exact_arithmetic():
    # Regular tetrahedron with vertices (1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1): edge^2 = 8 and the
    # circumcentre is the origin, so R^2 = 3 and (R / edge)^2 = 3/8 = (sqrt(6)/4)^2 exactly.
    v = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    edge2 = {sum((Fraction(a) - b) ** 2 for a, b in zip(v[i], v[j])) for i in range(4) for j in range(i + 1, 4)}
    radius2 = {sum(Fraction(a) ** 2 for a in p) for p in v}
    assert edge2 == {8} and radius2 == {3}
    assert Fraction(radius2.pop(), edge2.pop()) == Fraction(6, 16)
    c = Fraction(builder.CIRCUMRADIUS_PER_EDGE)
    assert abs(c * c - Fraction(3, 8)) < Fraction(1, 2 ** 52)          # the float is sqrt(3/8) to an ulp


@pytest.mark.parametrize("delta", DELTAS)
def test_torus_surface_triangles_are_about_equilateral(delta):
    kw = _built("R", delta)
    pts = np.asarray(kw["points"], dtype=float)
    tris = np.array([t for facet in kw["facets"] for t in facet])
    p = pts[tris]
    lengths = np.stack([np.linalg.norm(p[:, (k + 1) % 3] - p[:, k], axis=1) for k in range(3)], axis=1)
    area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    mean_ratio = 4 * math.sqrt(3) * area / (lengths ** 2).sum(1)      # 1 for an equilateral triangle
    assert mean_ratio.mean() >= 0.95 and (lengths.max(1) / lengths.min(1)).max() <= 1.6


def _turned_one_by_one(xyz, tris, outward):
    """The outward triangles as the builders first computed them, one triangle at a time."""
    out = []
    for t in tris:
        x = [np.array(xyz[i]) for i in t]
        normal = np.cross(x[1] - x[0], x[2] - x[0])
        out.append(t if np.dot(normal, outward(x)) > 0 else (t[0], t[2], t[1]))
    return out


@pytest.mark.parametrize("center", [(0.0, 0.0, 0.0), (1.25, -3.7, 1e3)])
def test_sphere_and_torus_triangles_point_outward_one_by_one(center):
    # The builders turn all triangles of a surface at once; each must be as it was when turned alone.
    c = np.array(center)
    out = builder.sphere_patch(center, 0.3, frequency=5)
    tris = [tuple(t) for t in out["triangles"].tolist()]
    assert _turned_one_by_one(out["points"], tris, lambda x: sum(x) - 3 * c) == tris
    out = builder.torus_patch(center, 1.0, 0.3, counts=(24, 16))
    tris = [tuple(t) for t in out["triangles"].tolist()]

    def from_circle(x):
        mid = sum(x) / 3
        flat = (mid - c) * (1.0, 1.0, 0.0)
        return mid - (c + flat / np.linalg.norm(flat))
    assert _turned_one_by_one(out["points"], tris, from_circle) == tris
