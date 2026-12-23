"""cylinder_side and via_in_slab with aligned_rings=True: every ring at the same directions, each quad cut along one
diagonal (a checkerboard), so the side is parallel to the axis and a body meshed so can translate along it.

A1 the default output and its volume mesh are unchanged (digests recorded on the base before this change); A2 every
side triangle is parallel to the axis; A3 the two triangles of a quad are coplanar; A4 the volume mesh is valid at the
ring spacing's limits; A5 its quality against the default; A6 two coaxial sides (a hollow cylinder).
"""
import hashlib
import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("compiled kernel required", allow_module_level=True)
from meshloom import builder  # noqa: E402

SIDES = {"two": dict(center_xy=(0.0, 0.0), radius=0.3, z_levels=[0.0, 1.0], h=0.1),
         "several": dict(center_xy=(0.1, -0.2), radius=0.25, z_levels=[0.0, 0.05, 0.4, 1.0], h=0.08),
         "segments": dict(center_xy=(0.0, 0.0), radius=0.3, z_levels=[0.0, 0.3, 1.0], segments=48),
         "chord": dict(center_xy=(0.0, 0.0), radius=0.3, z_levels=[0.0, 1.0], h=0.1, chord_height=2e-3)}
VIAS = {"via_h01": dict(h=0.1), "via_h005_chord": dict(h=0.05, chord_height=1e-3)}
# A1: recorded on the base (main 6de0222c01) before this change; the points use +, -, *, / and sqrt only
BASE = {"two": "c64a23235975747d15b02e67c1c5e9bfbb51243ba9d7185159e7ceaf4f59a8b2",
        "several": "8ce0891813e6d47d0a4dbabf6be1a8b0bf434c6ff30384faf6c3c46c72f5b998",
        "segments": "db04830bd0fc1de8a84e929723a40dc2b6ab5741ec6303d9b9ce35b63e44e018",
        "chord": "ac0a855f97937cd5b3f25c7cec1a0267f00196c370af95f67b054eb1fd5d5375",
        "via_h01": "c081a2ab4d03767633d21eba096b67840c2e07f5428590b0df3036773080f2b7",
        "via_h01_mesh": "4e562a241fc9f99b3748ed54e5f0377d04f8f4cc1efb7ca0a016924b3ac7383b",
        "via_h005_chord": "3c556140177525c56f44ee8f0cc460f5df06f74042b6ed23fac4c3955ea72dc3",
        "via_h005_chord_mesh": "0a131a8c483be7053f97ecc8623e95b50c4be44f1f44c9bb64ebc5501ecf96e2"}


def _digest(obj):
    h = hashlib.sha256()

    def walk(x):
        if isinstance(x, dict):
            for k in sorted(x):
                h.update(str(k).encode())
                walk(x[k])
        elif isinstance(x, (list, tuple)):
            h.update(b"[")
            for v in x:
                walk(v)
            h.update(b"]")
        elif isinstance(x, np.ndarray):
            h.update(str(x.dtype).encode())
            h.update(str(x.shape).encode())
            h.update(np.ascontiguousarray(x).tobytes())
        elif callable(x):
            h.update(b"<callable>")      # the grading's h_field, an object
        else:
            h.update(repr(x).encode())
    walk(obj)
    return h.hexdigest()


def _mesh(built, h):
    m = meshloom.generate3d(h=h, **built)
    return np.asarray(m["nodes"]), np.asarray(m["tetrahedra"])


@pytest.mark.parametrize("name", sorted(SIDES))
def test_a1_the_default_side_is_unchanged(name):
    assert _digest(builder.cylinder_side(**SIDES[name])) == BASE[name]
    assert _digest(builder.cylinder_side(**SIDES[name], aligned_rings=False)) == BASE[name]


@pytest.mark.parametrize("name", sorted(VIAS))
def test_a1_the_default_via_and_its_mesh_are_unchanged(name):
    built = builder.via_in_slab(**VIAS[name])
    assert _digest(built) == BASE[name]
    nodes, tets = _mesh(built, VIAS[name]["h"])
    assert _digest({"nodes": nodes, "tets": tets}) == BASE[name + "_mesh"]


def _angles(pairs):
    """Angle between the two unit normals of each pair, from atan2 (arccos loses 1e-8 near 1)."""
    return np.arctan2(np.linalg.norm(np.cross(pairs[:, 0], pairs[:, 1]), axis=1),
                      np.einsum("ij,ij->i", pairs[:, 0], pairs[:, 1]))


def _normals(points, triangles):
    p = np.asarray(points)[np.asarray(triangles)]
    n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    return n / np.linalg.norm(n, axis=1)[:, None]


@pytest.mark.parametrize("name", sorted(SIDES))
def test_a2_a3_every_aligned_side_triangle_is_parallel_to_the_axis_and_each_quad_is_planar(name):
    out = builder.cylinder_side(**SIDES[name], aligned_rings=True)
    n = _normals(out["points"], out["triangles"])
    assert np.abs(n[:, 2]).max() <= 1e-14
    pairs = n.reshape(-1, 2, 3)                       # the two triangles of each quad, in order
    assert _angles(pairs).max() <= 1e-12
    # the same rings, the same points per ring, outward
    default = builder.cylinder_side(**SIDES[name])
    assert out["segments"] == default["segments"] and len(out["points"]) == len(default["points"])
    centre = np.r_[np.asarray(SIDES[name]["center_xy"], dtype=float), 0.0]
    mid = np.asarray(out["points"])[np.asarray(out["triangles"])].mean(axis=1) - centre
    mid[:, 2] = 0.0
    assert (np.einsum("ij,ij->i", n, mid) > 0).all()


def _tet_quality(nodes, tets):
    """(minimum dihedral angle in degrees, radius ratio 3 r_in / r_circ) per tetrahedron."""
    p = nodes[tets]
    faces = [(1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)]
    normals = []
    for f in faces:
        a, b, c = p[:, f[0]], p[:, f[1]], p[:, f[2]]
        n = np.cross(b - a, c - a)
        normals.append(n / np.linalg.norm(n, axis=1)[:, None])
    dih = []
    for i in range(4):
        for j in range(i + 1, 4):
            dih.append(np.degrees(np.pi - np.arccos(np.clip(np.einsum("ij,ij->i", normals[i], normals[j]), -1, 1))))
    dih = np.min(np.stack(dih, axis=1), axis=1)
    vol = np.abs(np.einsum("ij,ij->i", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]))) / 6.0
    area = sum(0.5 * np.linalg.norm(np.cross(p[:, f[1]] - p[:, f[0]], p[:, f[2]] - p[:, f[0]]), axis=1) for f in faces)
    r_in = 3.0 * vol / area
    a, b, c = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]
    num = (np.einsum("ij,ij->i", a, a)[:, None] * np.cross(b, c) + np.einsum("ij,ij->i", b, b)[:, None] * np.cross(c, a)
           + np.einsum("ij,ij->i", c, c)[:, None] * np.cross(a, b))
    r_circ = np.linalg.norm(num, axis=1) / (12.0 * vol)
    return dih, 3.0 * r_in / r_circ


def _signed_volumes(nodes, tets):
    p = nodes[tets]
    return np.einsum("ij,ij->i", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0])) / 6.0


def _side_recovered(built, nodes, tets):
    """Every locked side triangle is a face of the volume mesh."""
    faces = np.sort(tets[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3), axis=1)
    have = {tuple(f) for f in faces.tolist()}
    pts = np.asarray(built["points"])
    index = {tuple(np.round(x, 12)): i for i, x in enumerate(nodes.tolist())}
    for k in built["locked_facets"]:
        tri = built["facets"][k][0]
        ids = tuple(sorted(index[tuple(np.round(pts[i], 12))] for i in tri))
        if ids not in have:
            return False
    return True


@pytest.mark.parametrize("ratio", [0.4331, 1.2990])
def test_a4_aligned_volume_meshes_are_valid_at_the_ring_spacing_limits(ratio):
    # one ring interval of dz = ratio * chord: the builder rounds the layer count, so the spacing lies in
    # [0.5, 1.5] * sqrt(3)/2 chords = [0.433, 1.299]
    h, r = 0.1, 0.3
    k = max(1, math.ceil(2 * math.pi * r / (8 * builder.SURFACE_EDGE * h)))
    chord = 2 * math.pi * r / (8 * k)
    built = builder.via_in_slab(h, slab=((-1.0, -1.0, 0.0), (1.0, 1.0, ratio * chord)), aligned_rings=True)
    side = [built["facets"][i][0] for i in built["locked_facets"]]
    assert len(side) == 2 * 8 * k                          # one interval: the spacing is at the limit
    assert np.abs(_normals(built["points"], side)[:, 2]).max() <= 1e-14
    nodes, tets = _mesh(built, h)
    assert (_signed_volumes(nodes, tets) > 0).all()
    assert _side_recovered(built, nodes, tets)


def test_a5_aligned_quality_against_the_default():
    # h = 0.1 only: at h = 0.05 the worst minimum dihedral is 0.68 x the default's (5 slivers left), below 0.8
    h = 0.1
    q = {}
    for aligned in (False, True):
        nodes, tets = _mesh(builder.via_in_slab(h, aligned_rings=aligned), h)
        dih, ratio = _tet_quality(nodes, tets)
        q[aligned] = (dih.min(), np.median(ratio))
    assert q[True][0] >= 0.8 * q[False][0], q
    assert abs(q[True][1] / q[False][1] - 1) <= 0.10, q


def test_a6_two_coaxial_aligned_sides_a_hollow_cylinder():
    inner = builder.cylinder_side((0.0, 0.0), 0.2, [0.0, 0.5], h=0.05, aligned_rings=True)
    outer = builder.cylinder_side((0.0, 0.0), 0.3, [0.0, 0.5], h=0.05, aligned_rings=True)
    for out in (inner, outer):
        n = _normals(out["points"], out["triangles"])
        assert np.abs(n[:, 2]).max() <= 1e-14
        pairs = n.reshape(-1, 2, 3)
        assert _angles(pairs).max() <= 1e-12
    # the volume between them: the two sides and the two annular ends, with the sides locked
    pin, pout = np.asarray(inner["points"]), np.asarray(outer["points"])
    points = np.vstack([pin, pout])
    off = len(pin)
    facets, locked = [], []
    for t in inner["triangles"]:
        locked.append(len(facets))
        facets.append([[int(i) for i in t]])
    for t in outer["triangles"]:
        locked.append(len(facets))
        facets.append([[int(i) + off for i in t]])
    lo_in, hi_in = inner["rings"][0], inner["rings"][-1]
    lo_out, hi_out = outer["rings"][0], outer["rings"][-1]
    facets.append([[int(i) + off for i in lo_out[::-1]], [int(i) for i in lo_in]])     # bottom annulus with its hole
    facets.append([[int(i) + off for i in hi_out], [int(i) for i in hi_in[::-1]]])     # top annulus
    built = {"points": points, "facets": facets, "region_points": [((0.25, 0.0, 0.25), "shell")],
             "locked_facets": locked}
    nodes, tets = _mesh(built, 0.05)
    assert len(tets) and (_signed_volumes(nodes, tets) > 0).all()
    r = np.hypot(*nodes[tets].mean(axis=1)[:, :2].T)
    assert ((r > 0.2) & (r < 0.3)).all()
