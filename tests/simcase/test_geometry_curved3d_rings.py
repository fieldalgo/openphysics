# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Sampled surfaces of nested pairs are kept apart (review of #487, finding (b)).

A cylinder side is sampled as inscribed rings, a sphere as an inscribed geodesic polyhedron. In a nested
pair (a disk in its parent disk, a sphere in a sphere, a sphere in a cylinder) the outer surface's facets lie
up to a sagitta inside its exact surface, and with a thin gap they crossed the inner one. meshloom then
refused the hand-off in its own words (InvalidPLC "segment ... and facet ... intersect", or a RecoveryError).
Both surfaces of a nested pair with least gap t are now sampled at s_p = min(h_s, 1.2 t), the size the
estimate already counts that gap at; an inscribed ring of chord s_p has sagitta s_p^2 / (8R) = 0.18 t^2 / R,
below t for t < 5.5 R. prepare asserts on every hand-off that the sampled surfaces of nested pairs do not
meet, and refuses by name if they ever do.

Gate G-RX (pre-registered 2026-11-29, before measuring): 5 kinds x 6 gaps (gap / R =
1e-1 ... 1e-6, R = 1 mm, h 1 mm), with 3e-2, 2e-2 and 3e-3 added (2026-11-29, before they were measured) so that each kind
the bounding-box stem lets through has at least three hand-offs below the hand-off limit (a sphere in a
cylinder has none until review finding 12: its box leaves the circle for any gap below 0.29 R):
- on every hand-off (built with the element limit raised to 1e7, prepare only), no sampled point of an inner
  surface lies outside or on its outer surface's sampled solid (exact orientation tests per convex band, after
  accepting at once the points within the band's inradius less a 1e-9 relative margin); a hand-off above the
  limit is refused by E-MESH-ESTIMATE, an accepted outcome. The limit was 1e9 when registered and was changed
  to 1e7 in review before the test had run at 1e9: at 1e9 the thinnest accepted gaps need hand-offs
  of about 1e7 points per surface;
- at the default limit each document meshes with G1c (a) 0 wrong-region tetrahedra and b1 <= 1, or is refused
  by name: by E-MESH-ESTIMATE, or (a sphere in a cylinder, until review finding 12) by the bounding-box stem;
- a document under the limit is never refused in the rule's words, at either limit: the rule is the hand-off
  assertion, which the gap sampling must keep from firing. (Tightened in review, 2026-12-01: the gate first
  also accepted the rule's refusal, so it passed with the gap sampling removed.)
- one deliberately coarse hand-off (the gap sizes not applied, the assertion off) crosses, and the exact branch
  of the independent check is the one that finds it; with the assertion on, prepare refuses it in its words;
- the reproduction documents (nested cylinders, gaps 0.05, 0.02, 0.01 mm, the inner one blind, limit 1e7) mesh,
  with no crossing in their hand-offs.

Tiers: pull requests run G-RX at gaps 0.1, 0.01 and thinner (the thin hand-offs of 0.01 are checked for
crossings there, so the gap sampling's absence still fails) and the reproduction document at 0.05; main pushes
(OPENPHYSICS_GEOMETRY3D_FULL=1) add the gaps 0.03 and 0.02, which mesh at the default limit, and the
reproduction documents at 0.02 and 0.01. Pull-request tier: 39 tests in 54 s on one core (2026-12-01).
"""

import os
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's kernel is not built", allow_module_level=True)

sys.path.insert(0, str(Path(__file__).parent))
import test_geometry_curved3d as T  # noqa: E402
from simcase.geometry_document import GeometryError  # noqa: E402
from simcase.geometry_engine3d import _prepare, build_mesh3d  # noqa: E402

@pytest.fixture(scope="session", autouse=True)
def _kernel_probe():
    """Print once per run which meshloom and kernel this pytest invocation imports (the root conftest puts
    each tree's packages/*/src first), and where the estimate's transition constants come from."""
    import hashlib
    from simcase import geometry_engine3d as E
    so = Path(meshloom.__file__).with_name("_kernel.abi3.so")
    digest = hashlib.sha256(so.read_bytes()).hexdigest() if so.exists() else "none"
    source = "engine" if hasattr(E, "TRANSITION_FACE") else "fallback"
    print(f"\nPROBE meshloom {meshloom.__file__} kernel sha256 {digest}; transition constants: {source}")


DOMAIN = (0, 6, 0, 6, 0, 3)
GAPS = ["0.1", "0.03", "0.02", "0.01", "0.003", "0.001", "0.0001", "0.00001", "0.000001"]
HANDOFF_LIMIT = 10 ** 7
FAR = T._box("far", 0, 0.5, 0, 0.5, 0, 0.5, "m2")           # keeps concentric spheres off the builder route


def _mm(v):
    v = Fraction(v)
    return int(v) if v.denominator == 1 else float(v)


def kind(name, gap):
    g = Fraction(gap)
    if name == "coaxial disks":
        return [T._cyl("ring", 3, 3, 1, 0, 2, "m1"), T._cyl("core", 3, 3, _mm(1 - g), 0, 1, "cu")]
    if name == "off-centre disks":
        return [T._cyl("ring", 3, 3, 1, 0, 2, "m1"), T._cyl("core", _mm(3 + Fraction(1, 2) - g), 3, 0.5, 0, 1, "cu")]
    if name == "concentric spheres":
        return [FAR, T._sph("shell", 3, 3, 1.5, 1, "m1"), T._sph("core", 3, 3, 1.5, _mm(1 - g), "cu")]
    if name == "off-centre spheres":
        return [FAR, T._sph("shell", 3, 3, 1.5, 1, "m1"), T._sph("pea", _mm(3 + Fraction(1, 2) - g), 3, 1.5, 0.5, "cu")]
    return [T._cyl("can", 3, 3, 1, 0, 3, "m1"), T._sph("ball", 3, 3, 1.5, _mm(1 - g), "cu")]


KINDS = ["coaxial disks", "off-centre disks", "concentric spheres", "off-centre spheres", "a sphere in a cylinder"]
FULL = os.environ.get("OPENPHYSICS_GEOMETRY3D_FULL") == "1"
#: the rows that mesh hundreds of thousands of tetrahedra at the default limit: main pushes only
MAIN_ONLY_GAPS = {"0.03", "0.02"}
ROWS = [(name, gap) for name in KINDS for gap in GAPS if FULL or gap not in MAIN_ONLY_GAPS]
REPRODUCTION_GAPS = ["0.05", "0.02", "0.01"] if FULL else ["0.05"]
BBOX = "a sphere lies strictly inside one region"


def _doc(feats, limit=None):
    return T.s1.doc(feats, domain=DOMAIN, background="bg", size="1 mm",
                    mesh=None if limit is None else {"element_count_limit": limit})


# ----------------------------------------------------------------------------- an independent hand-off check

def _q(p):
    return tuple(Fraction(float(c)) for c in p)


def _orient(a, b, c, d):
    """The sign of det(b - a, c - a, d - a), exact."""
    ux, uy, uz = (b[i] - a[i] for i in range(3))
    vx, vy, vz = (c[i] - a[i] for i in range(3))
    wx, wy, wz = (d[i] - a[i] for i in range(3))
    det = ux * (vy * wz - vz * wy) - uy * (vx * wz - vz * wx) + uz * (vx * wy - vy * wx)
    return (det > 0) - (det < 0)


def _solids(ho):
    """Each sampled surface as (feature index, [(z range, points, triangles)]): a cylinder run as one convex band
    per pair of consecutive rings, a sphere as one convex solid."""
    out = []
    for run in ho.runs:
        pts = np.asarray(run["out"]["points"], float)
        tri = np.asarray(run["out"]["triangles"])
        zs = sorted(set(pts[:, 2].tolist()))
        tz = pts[tri, 2]
        lo, hi = tz.min(axis=1), tz.max(axis=1)
        bands = []
        for za, zb in zip(zs, zs[1:]):
            bands.append(((za, zb), pts, tri[(lo >= za) & (hi <= zb)].tolist()))
        out.append(("cylinder", run["column"], pts, bands))
    for i, sd in ho.spheres.items():
        pts = np.asarray(sd["out"]["points"], float)
        out.append(("sphere", i, pts, [((-np.inf, np.inf), pts, np.asarray(sd["out"]["triangles"]).tolist())]))
    return out


def _strictly_inside(p, band):
    (za, zb), pts, tris = band
    centre = _q(pts[[v for t in tris for v in t]].mean(axis=0))
    q = _q(p)
    for t in tris:
        a, b, c = (_q(pts[v]) for v in t)
        side = _orient(a, b, c, q)
        if side == 0 or side != _orient(a, b, c, centre):
            return False
    return True


def _inradius(band, axis):
    """The least distance from ``axis`` (the mean of the band's points over the axes it spans) to the band's
    facet planes, over x, y for a cylinder band (a hull of two rings contains the cylinder of its rings'
    inradius) and x, y, z for a sphere."""
    (za, zb), pts, tris = band
    t = np.asarray(tris)
    a, b, c = pts[t[:, 0]], pts[t[:, 1]], pts[t[:, 2]]
    if axis == 2:                                     # the ring edges: horizontal triangle edges
        edges = [(p, q) for p, q in ((a, b), (b, c), (c, a))]
        centre = pts[:, :2].mean(axis=0)
        best = np.inf
        for p, q in edges:
            flat = np.isclose(p[:, 2], q[:, 2], rtol=0, atol=0)
            e = (q - p)[flat][:, :2]
            if len(e):
                d = np.abs(e[:, 0] * (centre[1] - p[flat][:, 1]) - e[:, 1] * (centre[0] - p[flat][:, 0]))
                best = min(best, float(np.min(d / np.linalg.norm(e, axis=1))))
        return centre, best
    centre = pts.mean(axis=0)
    n = np.cross(b - a, c - a)
    n /= np.linalg.norm(n, axis=1)[:, None]
    return centre, float(np.min(np.abs(np.einsum("ij,ij->i", a - centre, n))))


EXACT = {"decided": 0}


def crossings(ho) -> int:
    """Sampled points of one surface that lie on or outside a surface they should be inside: every point of a
    smaller surface whose exact centre axis lies within a larger one, within that one's z range. A point
    within the band's inradius less a 1e-9 relative margin is inside; every other point is decided by the
    exact orientation tests."""
    solids = _solids(ho)
    count = 0
    for ka, ia, pts_a, bands_a in solids:
        for kb, ib, pts_b, bands_b in solids:
            if (ka, ia) == (kb, ib):
                continue
            if np.ptp(pts_a[:, 0]) >= np.ptp(pts_b[:, 0]):
                continue                                  # a is not the smaller
            inside_box = all(pts_b[:, k].min() <= pts_a[:, k].min() and pts_a[:, k].max() <= pts_b[:, k].max()
                             for k in range(2))
            if not inside_box:
                continue
            pts_a = np.unique(pts_a, axis=0)
            pts_a = pts_a[np.argsort(pts_a[:, 2], kind="stable")]
            for band in bands_b:
                (za, zb), _, _ = band
                mine = pts_a[np.searchsorted(pts_a[:, 2], za, "left"):np.searchsorted(pts_a[:, 2], zb, "right")]
                if not len(mine):
                    continue
                dims = 2 if kb == "cylinder" else 3
                centre, rin = _inradius(band, 2 if kb == "cylinder" else 3)
                far = np.linalg.norm(mine[:, :dims] - centre, axis=1) >= rin * (1 - 1e-9)
                for p in mine[far]:
                    EXACT["decided"] += 1
                    if not _strictly_inside(p, band):
                        count += 1
    return count


# ----------------------------------------------------------------------------- G-RX

@pytest.mark.parametrize("name, gap", ROWS, ids=[f"{n}-{g}" for n, g in ROWS])
def test_g_rx_nested_sampled_surfaces_do_not_meet(name, gap, record_property, monkeypatch):
    feats = kind(name, gap)
    try:
        _, _, ho, _ = _prepare(_doc(feats, limit=HANDOFF_LIMIT))
    except GeometryError as err:
        record_property("hand-off", f"refused: {err.code} {err}")
        assert err.code == "E-MESH-ESTIMATE" or (err.code == "E-3D-COMBINATION" and BBOX in str(err)), str(err)
    else:
        n = crossings(ho)
        record_property("crossings", n)
        record_property("points", len(ho.points))
        assert n == 0
    monkeypatch.setattr(T, "GRID", DOMAIN[1::2])
    try:
        result = build_mesh3d(_doc(feats))
    except GeometryError as err:
        record_property("mesh", f"refused: {err.code}")
        assert err.code == "E-MESH-ESTIMATE" or (err.code == "E-3D-COMBINATION" and BBOX in str(err)), str(err)
        return
    met = T.g1c_metrics(result, feats, "bg")
    record_property("wrong", met["wrong"])
    record_property("b1_ratio", met["b1_ratio"])
    assert met["wrong"] == 0 and met["b1_ratio"] <= 1, met


@pytest.mark.parametrize("gap", REPRODUCTION_GAPS)
def test_the_reproduction_documents_no_longer_cross(gap):
    feats = [T._cyl("ring", 3, 3, _mm(1 + Fraction(gap)), 0, 2, "m1"), T._cyl("core", 3, 3, 1, 0, 1, "cu")]
    result = build_mesh3d(_doc(feats, limit=10 ** 7))
    assert crossings(result.handoff) == 0
    assert len(result.mesh.tets) > 0


def _coarse(monkeypatch):
    from simcase import geometry_curved3d as G
    monkeypatch.setattr(G, "_gap_caps", lambda A: ([], {}))
    return G


def test_a_coarse_hand_off_crosses_and_the_exact_branch_finds_it(monkeypatch):
    G = _coarse(monkeypatch)
    monkeypatch.setattr(G, "_check_apart", lambda A, runs, spheres: None)
    feats = [T._cyl("ring", 3, 3, _mm(1 + Fraction("0.01")), 0, 2, "m1"), T._cyl("core", 3, 3, 1, 0, 1, "cu")]
    _, _, ho, _ = _prepare(_doc(feats, limit=HANDOFF_LIMIT))
    EXACT["decided"] = 0
    assert crossings(ho) > 0
    assert EXACT["decided"] > 0


def test_a_coarse_hand_off_is_refused_in_the_rule_s_words(monkeypatch):
    _coarse(monkeypatch)
    feats = [T._cyl("ring", 3, 3, _mm(1 + Fraction("0.01")), 0, 2, "m1"), T._cyl("core", 3, 3, 1, 0, 1, "cu")]
    with pytest.raises(GeometryError) as err:
        _prepare(_doc(feats, limit=HANDOFF_LIMIT))
    assert err.value.code == "E-3D-COMBINATION"
    assert err.value.path == "geometry.components.c.features[1]"
    assert str(err.value).startswith("cylinders 'ring' and 'core' are 0.01 mm apart, closer than their sampling ("), \
        str(err.value)
    assert str(err.value).endswith(" mm) can keep apart")


def test_the_diagnostic_gives_the_gap_s_sampling_size():
    """G1c seed 90 holds a nested pair 0.125 mm apart at h 0.25 mm: both sides of that slab are sampled at
    s_p = 0.15 mm, and I-SURFACE-SAMPLED says so; seed 0 has no thin nested gap and says nothing of it."""
    doc, _, _ = T.g1c_doc(90)
    infos = [d.message for d in build_mesh3d(doc).diagnostics if d.code == "I-SURFACE-SAMPLED"]
    marked = [m for m in infos if "h_s is s_p = min(h, 1.2 t) of a thin nested gap" in m]
    assert len(marked) == 2, infos
    assert all("h_s = 150000000 pm; m = " in m for m in marked), marked
    doc, _, _ = T.g1c_doc(0)
    assert not any("thin nested gap" in d.message for d in build_mesh3d(doc).diagnostics)
