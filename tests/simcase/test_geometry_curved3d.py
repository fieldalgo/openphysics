"""Stage 5, slice 5: general cylinders and spheres on the meshloom route (``simcase.geometry_curved3d``).

Pre-registered (2026-11-29, fixed before measuring):

- G1c: ``g1c_case(seed)`` adds to slice 1's ``g1_case(seed)`` (at most 8 boxes on the 4 x 3 x 2 mm grid,
  the same background rule), with ``random.Random(1_000_000 + seed)``: 1-3 cylinders, each at a random
  place in the feature list, centre on a 1/8 mm lattice, r in {1/8, ..., 6/8} mm, zmin < zmax from
  {0, 0.5, 1, 1.5, 2} mm, material ``mc<i>`` or void (probability 0.1); with probability 0.25 a draw copies
  an accepted cylinder's disk stacked on its cap; with probability 0.5 one sphere (centre on the 1/8
  lattice, r in {1/8, ..., 4/8} mm, material ``ms`` or void with probability 0.1). A draw is kept only if
  the independent predicate ``allowed`` below says so (exact rectangle, disk and sphere tests on the
  document's numbers, not engine code), up to 50 draws per feature. h = 0.25 mm. Pull requests: seeds
  range(0, 200, 8); ``OPENPHYSICS_GEOMETRY3D_FULL=1`` (main): all 200.
  (a) 0 tetrahedra whose exact centroid the oracle (the last feature containing it, exact point-in-box,
  -disk and -ball) puts in another region, except in a band of a curved surface: for a cylinder within its
  z range with r cos(pi/m) <= rho <= r, for a sphere between the sampled polyhedron's inradius and r, and
  only between the two regions that surface separates (the oracle with that feature left out). Caps and
  planar faces have no band. The band counts are reported.
  (a2) 0 tetrahedra in another region than the same oracle with every disk replaced by its sampled solid
  (meshloom's side sampling at the reported m and ring levels) and every sphere by its sampled polyhedron,
  exact half-space tests per convex piece, convexity of each piece checked exactly. ``cylinder_side``
  rotates consecutive rings by half a step, so a sampled side is not an m-gon prism and is convex per band
  between two consecutive rings, not as a whole (832-14,272 sample points strictly outside some side
  triangle's plane for r 0.125-0.5 mm and 1-3 ring intervals): a cylinder's pieces are its bands (the
  band's triangles and its two ring planes), a sphere's the whole polyhedron (a non-convex sphere would
  make its part report-only). (b2)'s V_poly takes the bands' volumes (divergence over the side triangles).
  (b1) per non-void region |V_mesh - V_exact| <= sum over the cylinders bounding it of
  2 pi r^2 (1 - cos(pi/m)) L + sum over the spheres bounding it of 4 pi r^2 (r - rho_in) + 1e-12 V_domain.
  (b2) per non-void region |V_mesh - V_poly| <= 1e-12 V_domain, V_poly the exact volume with each disk
  and sphere replaced by its sampled solid.
  G2 (0 violations), G3 (V1 = 0, V2 holds) and G10 (V5 delta <= 1e-15) on every G1c mesh.
- G6: one document per new refusal: code, path and the names.
- P6 (main): coax E6 against the reference heat rate; X1 (reported): a via through two layers, extrude
  route against the meshloom route.
"""

from __future__ import annotations

import math
import os
import random
import re
import sys
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's kernel is not built", allow_module_level=True)

sys.path.insert(0, str(Path(__file__).parent))
import test_geometry_engine3d as s1  # noqa: E402
from meshloom import builder  # noqa: E402
from simcase.geometry_document import GeometryError  # noqa: E402
from simcase.geometry_engine3d import build_mesh3d  # noqa: E402

FULL = os.environ.get("OPENPHYSICS_GEOMETRY3D_FULL") == "1"
G1C_SEEDS = list(range(200)) if FULL else list(range(0, 200, 8))
GRID = s1.GRID
MM = Fraction(1, 1000)
Z_LEVELS = [Fraction(k, 2) for k in range(5)]                  # 0, 0.5, ..., 2 mm


# ----------------------------------------------------------------------------- the generator

def _box_rect(b):
    return tuple(Fraction(b[k]) for k in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"))


@lru_cache(maxsize=None)
def _clipped(zmin, zmax, top):
    return max(Fraction(zmin), Fraction(0)), min(Fraction(zmax), Fraction(top))


def _clip_z(c):
    return _clipped(c["zmin"], c["zmax"], GRID[2])


def _disk_vs_rect(cx, cy, r, x0, x1, y0, y1):
    """"inside" (open disk strictly inside the open rectangle), "out" (closed sets disjoint) or "meets"."""
    if x0 < cx - r and cx + r < x1 and y0 < cy - r and cy + r < y1:
        return "inside"
    dx, dy = max(x0 - cx, 0, cx - x1), max(y0 - cy, 0, cy - y1)
    return "out" if dx * dx + dy * dy > r * r else "meets"


def allowed(features) -> bool:
    """The independent predicate of the slice 5 conditions (conservative: stricter than the contract)."""
    boxes = [f for f in features if f["type"] == "box"]
    cyls = [f for f in features if f["type"] == "cylinder"]
    sphs = [f for f in features if f["type"] == "sphere"]
    for c in cyls:
        cx, cy, r = Fraction(c["cx"]), Fraction(c["cy"]), Fraction(c["r"])
        z0, z1 = _clip_z(c)
        if not (0 < cx - r and cx + r < GRID[0] and 0 < cy - r and cy + r < GRID[1]):
            return False
        for b in boxes:
            x0, x1, y0, y1, bz0, bz1 = _box_rect(b)
            if bz0 <= z1 and z0 <= bz1 and _disk_vs_rect(cx, cy, r, x0, x1, y0, y1) == "meets":
                return False
    for j, b in enumerate(cyls):
        for a in cyls[:j]:
            d2 = (Fraction(a["cx"]) - Fraction(b["cx"])) ** 2 + (Fraction(a["cy"]) - Fraction(b["cy"])) ** 2
            ra, rb = Fraction(a["r"]), Fraction(b["r"])
            (a0, a1), (b0, b1) = _clip_z(a), _clip_z(b)
            disjoint, nested = d2 > (ra + rb) ** 2, ra != rb and d2 < (ra - rb) ** 2
            equal = d2 == 0 and ra == rb
            if max(a0, b0) < min(a1, b1) and not (disjoint or nested):
                return False
            if max(a0, b0) == min(a1, b1) and not (disjoint or nested or equal):
                return False
    for k, s in enumerate(sphs):
        c = [Fraction(s[f"c{a}"]) for a in "xyz"]
        r = Fraction(s["r"])
        lo, hi = [v - r for v in c], [v + r for v in c]
        if not all(0 < lo[i] and hi[i] < GRID[i] for i in range(3)):
            return False
        for b in boxes:
            bb = _box_rect(b)
            inside = all(bb[2 * i] < lo[i] and hi[i] < bb[2 * i + 1] for i in range(3))
            apart = any(hi[i] < bb[2 * i] or bb[2 * i + 1] < lo[i] for i in range(3))
            if not (inside or apart):
                return False
        for cy_ in cyls:
            cx, cyy, rc = Fraction(cy_["cx"]), Fraction(cy_["cy"]), Fraction(cy_["r"])
            z0, z1 = _clip_z(cy_)
            far = max((x - cx) ** 2 + (y - cyy) ** 2 for x in (lo[0], hi[0]) for y in (lo[1], hi[1]))
            dx, dy = max(lo[0] - cx, 0, cx - hi[0]), max(lo[1] - cyy, 0, cyy - hi[1])
            inside = z0 < lo[2] and hi[2] < z1 and far < rc * rc
            apart = hi[2] < z0 or z1 < lo[2] or dx * dx + dy * dy > rc * rc
            if not (inside or apart):
                return False
        for t in sphs[:k]:
            d2 = sum((c[i] - Fraction(t[f"c{a}"])) ** 2 for i, a in enumerate("xyz"))
            rt = Fraction(t["r"])
            if not (d2 > (r + rt) ** 2 or (r != rt and d2 < (r - rt) ** 2)):
                return False
    return True


def _q(v: Fraction):
    """A lattice value as the document writes it (an int or a float exact in binary)."""
    return int(v) if v.denominator == 1 else float(v)


def g1c_case(seed):
    boxes, background = s1.g1_case(seed)
    rng = random.Random(1_000_000 + seed)
    feats = [dict(b) for b in boxes]
    cyls = []
    for i in range(rng.randint(1, 3)):
        for _ in range(50):
            stack = cyls and rng.random() < 0.25
            base = rng.choice(cyls) if stack else None
            if stack and (base["zmin"] > 0 or base["zmax"] < GRID[2]):
                if base["zmax"] < GRID[2] and (base["zmin"] == 0 or rng.random() < 0.5):
                    z0 = Fraction(base["zmax"])
                    z1 = rng.choice([z for z in Z_LEVELS if z > z0])
                else:
                    z1 = Fraction(base["zmin"])
                    z0 = rng.choice([z for z in Z_LEVELS if z < z1])
                cx, cy, r = Fraction(base["cx"]), Fraction(base["cy"]), Fraction(base["r"])
            else:
                cx, cy = Fraction(rng.randint(0, 8 * GRID[0]), 8), Fraction(rng.randint(0, 8 * GRID[1]), 8)
                r = Fraction(rng.randint(1, 6), 8)
                z0, z1 = sorted(rng.sample(Z_LEVELS, 2))
            material = None if rng.random() < 0.1 else f"mc{i}"
            c = {"name": f"c{i}", "type": "cylinder", "cx": _q(cx), "cy": _q(cy), "r": _q(r), "zmin": _q(z0),
                 "zmax": _q(z1), "material": material}
            at = rng.randint(0, len(feats))
            trial = feats[:at] + [c] + feats[at:]
            if allowed(trial):
                feats, cyls = trial, cyls + [c]
                break
    if rng.random() < 0.5:
        for _ in range(50):
            c = [Fraction(rng.randint(0, 8 * GRID[a]), 8) for a in range(3)]
            r = Fraction(rng.randint(1, 4), 8)
            material = None if rng.random() < 0.1 else "ms"
            s = {"name": "s0", "type": "sphere", "cx": _q(c[0]), "cy": _q(c[1]), "cz": _q(c[2]), "r": _q(r),
                 "material": material}
            at = rng.randint(0, len(feats))
            trial = feats[:at] + [s] + feats[at:]
            if allowed(trial):
                feats = trial
                break
    return feats, background


def g1c_doc(seed):
    feats, background = g1c_case(seed)
    return s1.doc(feats, domain=(0, GRID[0], 0, GRID[1], 0, GRID[2]), background=background, size="0.25 mm"), \
        feats, background


# ----------------------------------------------------------------------------- the oracle

@lru_cache(maxsize=None)
def _R(v_mm):
    """A document value in mm as the exact rational of its metre double (rule H1)."""
    return Fraction(float(Fraction(v_mm) * MM))


# The comparisons below are first made in floating point: a difference far above the rounding of its terms (FAR times
# their size; the rounding is below 1e-14 of it) has the sign of the exact one. Any other is decided in rationals.
FAR = 1e-11


class Centroid:
    """The centroid of four mesh points: ``near``, its coordinates in floating point, and the exact ones by index."""

    def __init__(self, corners):
        self.corners = corners
        self.near = [sum(c)/4 for c in zip(*corners)]
        self.exact = [None]*3

    def __getitem__(self, i):
        if self.exact[i] is None:
            self.exact[i] = sum(Fraction(c[i]) for c in self.corners) / 4
        return self.exact[i]


def _near(p):
    return p.near if isinstance(p, Centroid) else [float(p[0]), float(p[1]), float(p[2])]


@lru_cache(maxsize=None)
def _exact(values):
    """The rationals of a feature's document values (mm) in metres, and their floats."""
    out = tuple(_R(v) for v in values)
    return out, tuple(float(v) for v in out)


def _between(lo, v, hi, near_lo, near, near_hi):
    """lo <= v() <= hi; ``near_lo``, ``near`` and ``near_hi`` are the three in floating point."""
    margin = FAR*(abs(near_lo) + abs(near) + abs(near_hi))
    if near_lo + margin < near < near_hi - margin:
        return True
    if near < near_lo - margin or near > near_hi + margin:
        return False
    return lo <= v() <= hi


def _gap(p, centre, radius):
    """A number with the sign of |p - centre|^2 - radius^2 over the first len(centre) coordinates; both arguments are
    pairs (exact, floats) as from ``_exact``."""
    at = _near(p)
    d2 = size = 0.0
    for i, c in enumerate(centre[1]):
        d = at[i] - c
        d2 += d*d
        size += abs(at[i]) + abs(c)
    r = radius[1]
    gap = d2 - r*r
    if abs(gap) > FAR*(size + r)**2:
        return gap
    return sum((p[i] - c) ** 2 for i, c in enumerate(centre[0])) - radius[0] ** 2


def _contains(f, p, sampled=None):
    """f contains the point p (exact, metres); with ``sampled`` a cylinder or sphere is its sampled solid
    where it has one."""
    at = _near(p)
    if f["type"] == "box":
        exact, near = _exact((f["xmin"], f["ymin"], f["zmin"], f["xmax"], f["ymax"], f["zmax"]))
        return all(_between(exact[i], lambda: p[i], exact[i + 3], near[i], at[i], near[i + 3]) for i in range(3))
    if f["type"] == "cylinder":
        exact, near = _exact((f["cx"], f["cy"], f["r"], *_clip_z(f)))
        if not _between(exact[3], lambda: p[2], exact[4], near[3], at[2], near[4]):
            return False
        if sampled is not None:
            solid = sampled.run_at(f["name"], p)
            solid = solid and solid[3]
            if solid is not None:
                return solid.contains(p)
        return _gap(p, (exact[:2], near[:2]), (exact[2], near[2])) < 0
    if sampled is not None and f["name"] in sampled.spheres:
        return sampled.spheres[f["name"]].contains(p)
    exact, near = _exact((f["cx"], f["cy"], f["cz"], f["r"]))
    return _gap(p, (exact[:3], near[:3]), (exact[3], near[3])) < 0


def _region(f):
    return f.get("region") or f["name"]


def oracle(feats, background, p, *, sampled=None, skip=None):
    for f in reversed(feats):
        if f is skip:
            continue
        if _contains(f, p, sampled):
            return _region(f), f["material"]
    return "background", background


# ----------------------------------------------------------------------------- sampled solids

def _orient(a, b, c, d):
    u = [b[i] - a[i] for i in range(3)]
    v = [c[i] - a[i] for i in range(3)]
    w = [d[i] - a[i] for i in range(3)]
    return (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
            + u[2] * (v[0] * w[1] - v[1] * w[0]))


class Solid:
    """A sampled solid from outward triangles, as convex pieces tested by exact half-spaces on the doubles'
    rationals: a sphere's polyhedron is one piece; a cylinder run is not convex as a whole (consecutive rings
    are rotated by half a step, so the side folds inward along every ring), and its pieces are the bands
    between consecutive rings, each the convex hull of its two rings (an antiprism) between their planes."""

    def __init__(self, points, triangles, zlo=None, zhi=None):
        self.P = [[Fraction(float(c)) for c in p] for p in np.asarray(points).tolist()]
        self.T = np.asarray(triangles).tolist()
        self.zlo, self.zhi = zlo, zhi
        if zlo is None:
            self.pieces = [(None, None, [(self.P[a], self.P[b], self.P[c]) for a, b, c in self.T],
                            list(range(len(self.P))))]
        else:
            bands: dict = {}
            for t in self.T:
                zs = tuple(sorted({self.P[v][2] for v in t}))
                bands.setdefault(zs, []).append(t)
            self.pieces = []
            for (za, zb), ts in sorted(bands.items()):
                verts = sorted({v for t in ts for v in t})
                self.pieces.append((za, zb, [(self.P[a], self.P[b], self.P[c]) for a, b, c in ts], verts))
        self.near = []                                    # each piece's planes in floating point: (point, normal, size)
        for za, zb, planes, _ in self.pieces:
            a, b, c = np.array([[[float(x) for x in q] for q in t] for t in planes]).transpose(1, 0, 2)
            self.near.append((a, np.cross(b - a, c - a), np.abs(a).sum(axis=1),
                              np.abs(b - a).sum(axis=1)*np.abs(c - a).sum(axis=1),
                              None if za is None else float(za), None if zb is None else float(zb)))

    def contains(self, p) -> bool:
        at = np.array(_near(p))
        z = float(at[2])
        if self.zlo is not None and not _between(self.zlo, lambda: p[2], self.zhi, float(self.zlo), z,
                                                 float(self.zhi)):
            return False
        for (za, zb, planes, _), (a, normal, far, size, near_za, near_zb) in zip(self.pieces, self.near):
            if za is not None and not _between(za, lambda: p[2], zb, near_za, z, near_zb):
                continue
            value = np.einsum("ij,ij->i", at - a, normal)
            margin = FAR*(np.abs(at).sum() + far)*size
            if np.any(value > margin):
                continue
            if all(_orient(*planes[k], p) < 0 for k in np.flatnonzero(value >= -margin).tolist()):
                return True
        return False

    def convex(self) -> bool:
        """Every vertex of each piece on the inner side of each of its triangles' planes, or on it (exact)."""
        for _, _, planes, verts in self.pieces:
            pts = np.array([[float(c) for c in self.P[v]] for v in verts])
            for a, b, c in planes:
                fa = np.array([float(x) for x in a])
                n = np.cross(np.array([float(x) for x in b]) - fa, np.array([float(x) for x in c]) - fa)
                val = (pts - fa) @ n
                scale = float(np.abs(pts - fa).max() ** 3) or 1.0
                for k in np.flatnonzero(val > -1e-9 * scale).tolist():
                    if _orient(a, b, c, self.P[verts[k]]) > 0:
                        return False
        return True

    def volume(self) -> float:
        """The volume between the ring planes (cylinder run) or of the closed polyhedron (sphere)."""
        p = np.array([[float(c) for c in q] for q in self.P])
        t = np.asarray(self.T)
        a, b, c = p[t[:, 0]], p[t[:, 1]], p[t[:, 2]]
        if self.zlo is None:
            return float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6)
        o = p.mean(axis=0) * np.array([1, 1, 0])
        n = np.cross(b - a, c - a) / 2                                  # area-weighted normals
        cen = (a + b + c) / 3 - o
        return float((n[:, 0] * cen[:, 0] + n[:, 1] * cen[:, 1]).sum() / 2)


_RUN = re.compile(r"h_s = (\d+) pm; m = (\d+) points per ring; ring z levels ([\d, ]+) pm")
_FREQ = re.compile(r"frequency n = (\d+)")


class Sampled:
    """The sampled solids of a result, rebuilt with meshloom's public samplers from I-SURFACE-SAMPLED."""

    def __init__(self, result, feats):
        self.runs, self.spheres, self.m, self.inradius = {}, {}, {}, {}
        by_path = {d.path: d for d in result.diagnostics if d.code == "I-SURFACE-SAMPLED"}
        for i, f in enumerate(feats):
            d = by_path.get(f"geometry.components.c.features[{i}]")
            if d is None:
                continue
            if f["type"] == "cylinder":
                runs = []
                for hs, m, levels in _RUN.findall(d.message):
                    zs = [int(z) for z in levels.split(", ")]
                    out = builder.cylinder_side((float(_R(f["cx"])), float(_R(f["cy"]))), float(_R(f["r"])),
                                                [float(Fraction(z, 10 ** 12)) for z in zs], segments=int(m))
                    runs.append((Fraction(float(Fraction(zs[0], 10 ** 12))), Fraction(float(Fraction(zs[-1], 10 ** 12))),
                                 int(m), Solid(out["points"], out["triangles"], Fraction(float(Fraction(zs[0], 10 ** 12))),
                                               Fraction(float(Fraction(zs[-1], 10 ** 12)))), zs))
                self.runs[f["name"]] = runs
                self.m[f["name"]] = min(r[2] for r in runs)
            else:
                n = int(_FREQ.search(d.message).group(1))
                c = tuple(float(_R(f[f"c{a}"])) for a in "xyz")
                out = builder.sphere_patch(c, float(_R(f["r"])), frequency=n)
                s = Solid(out["points"], out["triangles"])
                self.spheres[f["name"]] = s
                pts, tri = np.asarray(out["points"]), np.asarray(out["triangles"])
                nrm = np.cross(pts[tri[:, 1]] - pts[tri[:, 0]], pts[tri[:, 2]] - pts[tri[:, 0]])
                nrm /= np.linalg.norm(nrm, axis=1)[:, None]
                self.inradius[f["name"]] = float(np.min(np.abs(np.einsum("ij,ij->i", pts[tri[:, 0]] - np.array(c), nrm))))

    def run_at(self, name, p):
        """The run of cylinder ``name`` at the height of point ``p``, or None."""
        z = _near(p)[2]
        for run in self.runs.get(name, []):
            if _between(run[0], lambda: p[2], run[1], float(run[0]), z, float(run[1])):
                return run
        return None

    def m_at(self, name, z):
        run = self.run_at(name, (0, 0, z))
        return run and run[2]


# ----------------------------------------------------------------------------- G1c metrics

EPS = Fraction(1, 10 ** 9)                      # mm: just inside or outside a rim


def _pt(x_mm, y_mm, z_mm):
    return [_R(x_mm), _R(y_mm), _R(z_mm)]


def _z_slabs(feats):
    zs = {Fraction(0), Fraction(GRID[2])}
    for f in feats:
        if f["type"] == "box":
            zs |= {min(max(Fraction(f[k]), Fraction(0)), Fraction(GRID[2])) for k in ("zmin", "zmax")}
        elif f["type"] == "cylinder":
            zs |= set(_clip_z(f))
    zs = sorted(zs)
    return list(zip(zs, zs[1:]))


def _rim(f, zm, sign):
    """A point just inside (sign -1) or outside (+1) cylinder f's rim at height zm (mm)."""
    return _pt(Fraction(f["cx"]) + Fraction(f["r"]) + sign * EPS, Fraction(f["cy"]), zm)


def _cyl_contains(a, b):
    d2 = (Fraction(a["cx"]) - Fraction(b["cx"])) ** 2 + (Fraction(a["cy"]) - Fraction(b["cy"])) ** 2
    return Fraction(b["r"]) < Fraction(a["r"]) and d2 < (Fraction(a["r"]) - Fraction(b["r"])) ** 2


def _sph_contains(a, b):
    d2 = sum((Fraction(a[f"c{k}"]) - Fraction(b[f"c{k}"])) ** 2 for k in "xyz")
    return Fraction(b["r"]) < Fraction(a["r"]) and d2 < (Fraction(a["r"]) - Fraction(b["r"])) ** 2


def exact_volumes(feats, background, sampled):
    """(V_exact, V_poly, b1 bound) per non-void region, m^3 (floats of the exact expressions)."""
    boxes = [f for f in feats if f["type"] == "box"]
    cyls = [f for f in feats if f["type"] == "cylinder"]
    sphs = [f for f in feats if f["type"] == "sphere"]
    exact, poly, bound = {}, {}, {}

    def add(d, region, v):
        d[region] = d.get(region, 0.0) + v

    planes = []
    for i, a in enumerate("xy"):
        vals = {0, GRID[i]} | {min(max(Fraction(b[f"{a}{e}"]), 0), GRID[i]) for b in boxes for e in ("min", "max")}
        planes.append(sorted(vals))
    mm3 = 1e-9
    for za, zb in _z_slabs(feats):
        zm, dz = (za + zb) / 2, float(zb - za)
        for xa, xb in zip(planes[0], planes[0][1:]):
            for ya, yb in zip(planes[1], planes[1][1:]):
                region, _ = oracle(boxes, background, _pt((xa + xb) / 2, (ya + yb) / 2, zm))
                add(exact, region, float((xb - xa) * (yb - ya)) * dz * mm3)
        act = [c for c in cyls if _clip_z(c)[0] <= za and zb <= _clip_z(c)[1]]
        for c in act:
            r = float(c["r"])
            inner = [e for e in act if _cyl_contains(c, e) and not any(_cyl_contains(g, e) and _cyl_contains(c, g)
                                                                         for g in act)]
            inside, _ = oracle(feats, background, _rim(c, zm, -1))
            outside, _ = oracle(feats, background, _rim(c, zm, +1))
            add(exact, inside, math.pi * (r * r - sum(float(e["r"]) ** 2 for e in inner)) * dz * mm3)
            if not any(_cyl_contains(g, c) for g in act):
                host, _ = oracle(boxes, background, _pt(c["cx"], c["cy"], zm))
                add(exact, host, -math.pi * r * r * dz * mm3)
            m = sampled.m_at(c["name"], _R(zm))
            if inside != outside and m is not None:
                b = 2 * math.pi * (r * 1e-3) ** 2 * (1 - math.cos(math.pi / m)) * dz * 1e-3
                add(bound, inside, b)
                add(bound, outside, b)
    for s in sphs:
        r = float(s["r"])
        top = [Fraction(s["cx"]), Fraction(s["cy"]), Fraction(s["cz"]) + Fraction(s["r"])]
        inside, _ = oracle(feats, background, _pt(top[0], top[1], top[2] - EPS))
        outside, _ = oracle(feats, background, _pt(top[0], top[1], top[2] + EPS))
        inner = [t for t in sphs if _sph_contains(s, t) and not any(_sph_contains(g, t) and _sph_contains(s, g)
                                                                      for g in sphs)]
        add(exact, inside, 4 / 3 * math.pi * (r ** 3 - sum(float(t["r"]) ** 3 for t in inner)) * mm3)
        if not any(_sph_contains(g, s) for g in sphs):
            host, _ = oracle([f for f in feats if f["type"] != "sphere"], background, _pt(s["cx"], s["cy"], s["cz"]))
            add(exact, host, -4 / 3 * math.pi * r ** 3 * mm3)
        if s["name"] in sampled.spheres and inside != outside:
            delta = sampled.spheres[s["name"]].volume() - 4 / 3 * math.pi * (r * 1e-3) ** 3
            add(poly, inside, delta)
            add(poly, outside, -delta)
            b = 4 * math.pi * (r * 1e-3) ** 2 * (r * 1e-3 - sampled.inradius[s["name"]])
            add(bound, inside, b)
            add(bound, outside, b)
    for c in cyls:
        z0, z1 = _clip_z(c)
        for zlo, zhi, m, solid, zs in sampled.runs.get(c["name"], []):
            levels = [Fraction(z, 10 ** 9) for z in zs]          # pm -> mm
            for za, zb in zip(levels, levels[1:]):
                if not (z0 <= za and zb <= z1):
                    continue
                zm = (za + zb) / 2
                inside, _ = oracle(feats, background, _rim(c, zm, -1))
                outside, _ = oracle(feats, background, _rim(c, zm, +1))
                if inside == outside:
                    continue
                sub = Solid([[float(v) for v in p] for p in solid.P],
                            [t for t in solid.T if all(float(_R(za)) <= float(solid.P[v][2]) <= float(_R(zb))
                                                       for v in t)], _R(za), _R(zb))
                delta = sub.volume() - math.pi * float(_R(c["r"])) ** 2 * float(_R(zb) - _R(za))
                add(poly, inside, delta)
                add(poly, outside, -delta)
    materials = {_region(f): f["material"] for f in feats}
    materials["background"] = background
    meshed = {r for r in exact if materials[r] is not None and exact[r] > 1e-30}
    return ({r: exact[r] for r in meshed}, {r: exact[r] + poly.get(r, 0.0) for r in meshed},
            {r: bound.get(r, 0.0) for r in meshed})


def _bands(feats, sampled):
    """(feature, test) pairs: test(p) is True in the band of that curved surface."""
    out = []
    for f in feats:
        if f["type"] == "cylinder":
            z0, z1 = (_R(z) for z in _clip_z(f))
            cx, cy, r = _R(f["cx"]), _R(f["cy"]), _R(f["r"])

            def band(p, f=f, z0=z0, z1=z1, cx=cx, cy=cy, r=r):
                centre = (cx, cy), (float(cx), float(cy))
                if _gap(p, centre, (r, float(r))) > 0:
                    return False
                run = sampled.run_at(f["name"], p)
                if run is None or not (z0 < p[2] < z1):
                    return False
                rin = float(r) * math.cos(math.pi / run[2]) * (1 - 1e-12)
                return _gap(p, centre, (Fraction(rin), rin)) >= 0
            out.append((f, band))
        elif f["type"] == "sphere" and f["name"] in sampled.inradius:
            c, r = [_R(f[f"c{a}"]) for a in "xyz"], _R(f["r"])
            rin = Fraction(sampled.inradius[f["name"]] * (1 - 1e-12))

            def band(p, c=c, r=r, rin=rin):
                centre = c, [float(v) for v in c]
                return _gap(p, centre, (r, float(r))) <= 0 <= _gap(p, centre, (rin, float(rin)))
            out.append((f, band))
    return out


def g1c_metrics(result, feats, background):
    m = result.mesh
    sampled = Sampled(result, feats)
    bands = _bands(feats, sampled)
    wrong = wrong2 = band_count = 0
    names = m.region_names
    nodes = m.nodes.tolist()
    for t, row in enumerate(m.tets.tolist()):
        cen = Centroid([nodes[v] for v in row])
        mine = names[m.regions[t]]
        region, material = oracle(feats, background, cen)
        if material is None or region != mine:
            ok = False
            for f, band in bands:
                if band(cen):
                    r2, m2 = oracle(feats, background, cen, skip=f)
                    if m2 is not None and r2 == mine:
                        ok = True
                        break
            band_count += ok
            wrong += not ok
        near = any(band(cen) for _, band in bands)
        if near:
            r2, m2 = oracle(feats, background, cen, sampled=sampled)
        else:
            r2, m2 = region, material
        wrong2 += m2 is None or r2 != mine
    p = m.nodes[m.tets]
    vol = np.abs(np.einsum("ti,ti->t", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]))) / 6
    mesh_volume = {n: float(vol[m.regions == i].sum()) for i, n in enumerate(names)}
    exact, poly, bound = exact_volumes(feats, background, sampled)
    vdom = GRID[0] * GRID[1] * GRID[2] * 1e-9
    assert set(mesh_volume) == set(exact), (sorted(mesh_volume), sorted(exact))
    b1 = max(abs(mesh_volume[n] - exact[n]) / (bound[n] + 1e-12 * vdom) for n in exact)
    b2 = max(abs(mesh_volume[n] - poly[n]) / vdom for n in exact)
    convex = all(s.convex() for runs in sampled.runs.values() for *_, s, _ in runs) and \
        all(s.convex() for s in sampled.spheres.values())
    return {"wrong": wrong, "band": band_count, "wrong2": wrong2, "b1_ratio": b1, "b2": b2, "convex": convex,
            "tets": len(m.tets)}


# ----------------------------------------------------------------------------- G2, G3, G10

PM = 10 ** 12


def _planar_surfaces(d):
    """Box and domain parts: name -> (axis, plane value, spans), metres (the H1 rationals)."""
    comp = d["geometry"]["components"]["c"]
    dom = {k: _R(v) for k, v in comp["domain"].items()}

    def box(b, names):
        out = {}
        for i, a in enumerate("xyz"):
            others = [o for o in range(3) if o != i]
            span = [(b["xyz"[o] + "min"], b["xyz"[o] + "max"]) for o in others]
            out[names(a + "0")] = (i, b[a + "min"], span)
            out[names(a + "1")] = (i, b[a + "max"], span)
        return out

    out = box(dom, lambda p: f"domain.{p}")
    for f in comp["features"]:
        if f["type"] == "box":
            out.update(box({k: _R(f[k]) for k in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")},
                           lambda p, n=f["name"]: f"{n}.{p}"))
    return out


def _curved_parts(d):
    """Cylinder sides and caps, sphere surfaces: name -> (kind, data) in metres (H1 rationals)."""
    out = {}
    for f in d["geometry"]["components"]["c"]["features"]:
        if f["type"] == "cylinder":
            z0, z1 = (_R(z) for z in _clip_z(f))
            c, r = (_R(f["cx"]), _R(f["cy"])), _R(f["r"])
            out[f"{f['name']}.side"] = ("side", c, r, z0, z1)
            out[f"{f['name']}.bottom"] = ("cap", c, r, z0)
            out[f"{f['name']}.top"] = ("cap", c, r, z1)
        elif f["type"] == "sphere":
            out[f"{f['name']}.surface"] = ("sphere", tuple(_R(f[f"c{a}"]) for a in "xyz"), _R(f["r"]))
    return out


def _on_part(part, pts, diag) -> bool:
    kind = part[0]
    if kind == "plane":
        _, axis, value, span = part
        others = [o for o in range(3) if o != axis]
        return all(p[axis] == value and all(lo <= p[o] <= hi for o, (lo, hi) in zip(others, span)) for p in pts)
    if kind == "side":
        _, c, r, z0, z1 = part
        return all(abs((p[0] - c[0]) ** 2 + (p[1] - c[1]) ** 2 - r * r) <= 2 * r * Fraction(1e-12) * diag
                   and z0 <= p[2] <= z1 for p in pts)
    if kind == "cap":
        _, c, r, z = part
        return all(p[2] == z and (p[0] - c[0]) ** 2 + (p[1] - c[1]) ** 2 <= r * r * (1 + Fraction(1e-12)) for p in pts)
    _, c, r = part
    return all(abs(sum((p[i] - c[i]) ** 2 for i in range(3)) - r * r) <= 2 * r * Fraction(1e-12) * diag for p in pts)


def g2c_violations(result, d) -> int:
    """G2 on the curved route: (1) every mesh face under a provenance name lies on that part (planar parts
    exactly, curved within 1e-12 of the diagonal); (2) every complex face lists the parts it lies on (a cap
    only where its cylinder's side is sampled at that level: a hidden cylinder names no face); (3) the mesh
    area under each planar name equals the complex faces' area with each circle's disk replaced by its
    sampled ring polygon (1e-12); (4) every exterior face in exactly one tag."""
    m, cx = result.mesh, result.complex
    parts = {n: ("plane",) + s for n, s in _planar_surfaces(d).items()}
    parts.update(_curved_parts(d))
    comp = d["geometry"]["components"]["c"]
    diag = Fraction(math.sqrt(sum(float(_R(comp["domain"][f"{a}max"]) - _R(comp["domain"][f"{a}min"])) ** 2
                                  for a in "xyz")))
    nodes = [[Fraction(float(c)) for c in row] for row in m.nodes.tolist()]
    bad = 0
    for name, faces in result.provenance_faces.items():
        for f in faces.tolist():
            bad += not _on_part(parts[name], [nodes[v] for v in f], diag)
    A = cx.analysis
    ring_pts = {}
    for run in result.handoff.runs:
        for z, ring in zip(run["levels"], run["out"]["rings"]):
            ring_pts[(run["column"], z)] = np.asarray(run["out"]["points"])[ring]
    sampled_at = {(c.f.id, z) for k, lv in A.ring_levels.items() for c in A.columns[k] for z in lv}
    col_of = {c.f.id: c.column for c in A.cyls}
    for face in cx.faces:
        if face.kind != "plane":
            bad += set(face.provenance) != ({f"{A.comp.features[face.feature].id}.side"} if face.kind == "cylinder"
                                            else {f"{A.comp.features[face.sphere].id}.surface"})
            continue
        pts = []
        for lp in face.loops:
            if isinstance(lp, tuple):
                d0 = A.columns[lp[1]][0]
                for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                    pts.append([Fraction(float(Fraction(d0.cx + dx * d0.r, PM))),
                                Fraction(float(Fraction(d0.cy + dy * d0.r, PM))), Fraction(float(Fraction(lp[2], PM)))])
            else:
                pts += [[Fraction(float(Fraction(c, PM))) for c in p] for p in lp]
        on = set()
        for n, part in parts.items():
            if part[0] in ("side", "sphere"):
                continue
            if part[0] == "cap":
                fid = n.rsplit(".", 1)[0]
                z = face.coord
                if (fid, z) not in sampled_at or col_of.get(fid) is None:
                    continue
            if _on_part(part, pts, diag):
                on.add(n)
        bad += on != set(face.provenance)
    for name, faces in result.provenance_faces.items():
        if parts[name][0] in ("side", "sphere"):
            continue
        p = m.nodes[faces]
        area = float(np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1).sum() / 2)
        exact = 0.0
        for f in cx.faces:
            if name not in f.provenance:
                continue
            a = float(f.area[0]) / PM ** 2
            circles = [(lp[1], lp[2], j == 0 and isinstance(f.loops[0], tuple)) for j, lp in enumerate(f.loops)
                       if isinstance(lp, tuple)] + [(k, z, False) for k, z in f.holes]
            for k, z, outer in circles:
                q = ring_pts[(k, z)]
                ring = float(np.sum(q[:, 0] * np.roll(q[:, 1], -1) - np.roll(q[:, 0], -1) * q[:, 1]) / 2)
                a += ring if outer else -abs(ring)
            exact += a
        bad += abs(area - exact) > 1e-12 * max(exact, 1e-30)
    tagged = [tuple(sorted(f)) for t in m.tagged_faces for f in m.tagged_faces[t].tolist()]
    bad += len(tagged) - len(set(tagged))
    exterior = {tuple(sorted(f)) for f in cx.faces if f.exterior for f in result.facet_faces[f.index].tolist()}
    bad += len(exterior ^ set(tagged))
    return bad


def worst_v5(result, d) -> float:
    """G10: V5's delta on every node of a curved surface against the document's exact pm parameters."""
    import test_geometry_engine3d_curved as s3
    worst = 0.0
    for name, (kind, c, R) in s3.curved_parts(d).items():
        faces = result.provenance_faces.get(name)          # a cylinder hidden everywhere has no side
        for v in (np.unique(faces).tolist() if faces is not None else []):
            p = [Fraction(float(x)) for x in result.mesh.nodes[v]]
            worst = max(worst, float((s3._delta_sphere if kind == "sphere" else s3._delta_cylinder)(p, c, R)))
    return worst


# ----------------------------------------------------------------------------- G1c, G2, G3, G10

@pytest.mark.parametrize("seed", G1C_SEEDS)
def test_g1c_g2_g3_g10_later_wins_with_cylinders_against_the_oracle(seed, record_property):
    d, feats, background = g1c_doc(seed)
    result = build_mesh3d(d)
    met = g1c_metrics(result, feats, background)
    met["v5"] = worst_v5(result, d)
    for key, value in met.items():
        record_property(key, value)
    assert met["wrong"] == 0, f"G1c(a) seed {seed}: {met}"
    assert met["wrong2"] == 0, f"G1c(a2) seed {seed}: {met}"
    assert met["convex"], f"G1c(a2) seed {seed}: a sampled piece is not convex"
    assert met["b1_ratio"] <= 1, f"G1c(b1) seed {seed}: {met}"
    assert met["b2"] <= 1e-12, f"G1c(b2) seed {seed}: {met}"
    assert g2c_violations(result, d) == 0, f"G2 seed {seed}"
    assert s1.v1_bad(result.mesh) == 0, f"G3 V1 seed {seed}"
    assert s1.check_v2(result)
    assert met["v5"] <= 1e-15, f"G10 seed {seed}"


def test_g1c_cases_exercise_what_slice_5_takes():
    """Counted over all 200 generated sets (no meshing): cylinders per set, spheres, stacks, nesting, rings
    (a slab level strictly inside a cylinder), void curved features."""
    counts = {"cylinders": [0, 0, 0, 0], "sphere": 0, "stacked": 0, "nested": 0, "ring": 0, "void": 0}
    for seed in range(200):
        feats, _ = g1c_case(seed)
        cyls = [f for f in feats if f["type"] == "cylinder"]
        counts["cylinders"][len(cyls)] += 1
        counts["sphere"] += any(f["type"] == "sphere" for f in feats)
        counts["void"] += any(f["type"] in ("cylinder", "sphere") and f["material"] is None for f in feats)
        counts["stacked"] += any(a is not b and (a["cx"], a["cy"], a["r"]) == (b["cx"], b["cy"], b["r"])
                                 and a["zmax"] == b["zmin"] for a in cyls for b in cyls)
        counts["nested"] += any(_cyl_contains(a, b) and max(_clip_z(a)[0], _clip_z(b)[0]) < min(_clip_z(a)[1], _clip_z(b)[1])
                                for a in cyls for b in cyls)
        levels = {Fraction(z) for f in feats if f["type"] in ("box", "cylinder") for z in (f["zmin"], f["zmax"])}
        counts["ring"] += any(_clip_z(c)[0] < z < _clip_z(c)[1] for c in cyls for z in levels)
    assert counts["cylinders"][0] == 0, counts
    assert min(counts["sphere"], counts["stacked"], counts["nested"], counts["ring"], counts["void"]) > 0, counts


# ----------------------------------------------------------------------------- the configurations slice 5 adds
#
# Each in the G1 domain (mm), checked with G1c's metrics, G2, G3 and G10.

def _cyl(name, cx, cy, r, z0, z1, material):
    return {"name": name, "type": "cylinder", "cx": cx, "cy": cy, "r": r, "zmin": z0, "zmax": z1, "material": material}


def _box(name, x0, x1, y0, y1, z0, z1, material, **kw):
    return {"name": name, "type": "box", "xmin": x0, "xmax": x1, "ymin": y0, "ymax": y1, "zmin": z0, "zmax": z1,
            "material": material, **kw}


def _sph(name, cx, cy, cz, r, material):
    return {"name": name, "type": "sphere", "cx": cx, "cy": cy, "cz": cz, "r": r, "material": material}


SCOPE = {
    "several cylinders": [_cyl("a", 1, 1, 0.5, 0, 2, "ma"), _cyl("b", 2.75, 1.5, 0.75, 0.5, 1.5, "mb"),
                          _cyl("c", 1, 2.25, 0.375, 0, 1, None)],
    "rings: a box top inside a cylinder": [_box("blk", 0, 4, 0, 3, 0, 1, "m1"), _cyl("via", 2, 1.5, 0.5, 0, 2, "cu")],
    "rings: the cylinder earlier, hidden in one slab": [_cyl("via", 2, 1.5, 0.5, 0, 2, "cu"),
                                                         _box("lid", 1, 3, 0.5, 2.5, 1, 2, "m1")],
    "coax": [_cyl("shell", 2, 1.5, 1.25, 0, 2, "k2"), _cyl("mid", 2, 1.5, 0.75, 0, 2, "k1"),
             _cyl("hole", 2, 1.5, 0.5, 0, 2, None)],
    "stacked cap to cap": [_cyl("lo", 2, 1.5, 0.5, 0, 1, "ma"), _cyl("hi", 2, 1.5, 0.5, 1, 2, "mb")],
    "stacked, one region": [_cyl("lo", 2, 1.5, 0.5, 0, 1, "ma"), {**_cyl("hi", 2, 1.5, 0.5, 1, 2, "ma"), "region": "lo"}],
    "spheres among prisms": [_box("blk", 0, 2, 0, 3, 0, 2, "m1"), _sph("s1", 1, 1.5, 1, 0.5, "ms"),
                             _sph("s2", 3, 1.5, 1, 0.5, None), _sph("s3", 1, 1.5, 1, 0.25, "mt")],
    "a sphere in a cylinder": [_cyl("via", 2, 1.5, 0.75, 0, 2, "cu"), _sph("s", 2, 1.5, 1, 0.375, "ms")],
    "a void cylinder in a box, capped inside": [_box("blk", 0.5, 3.5, 0.5, 2.5, 0.5, 1.5, "m1"),
                                                _cyl("pore", 2, 1.5, 0.5, 0.75, 1.25, None)],
}


@pytest.mark.parametrize("case", sorted(SCOPE))
def test_slice5_configurations_mesh_against_the_oracle(case, record_property):
    feats = SCOPE[case]
    assert allowed(feats), case
    d = s1.doc(feats, domain=(0, GRID[0], 0, GRID[1], 0, GRID[2]), background="bg", size="0.25 mm")
    result = build_mesh3d(d)
    met = g1c_metrics(result, feats, "bg")
    met["v5"] = worst_v5(result, d)
    for key, value in met.items():
        record_property(key, value)
    assert met["wrong"] == 0 and met["wrong2"] == 0 and met["convex"]
    assert met["b1_ratio"] <= 1 and met["b2"] <= 1e-12
    assert g2c_violations(result, d) == 0
    assert s1.v1_bad(result.mesh) == 0 and s1.check_v2(result)
    assert met["v5"] <= 1e-15


def test_a_slab_level_inside_a_cylinder_is_a_ring_and_a_shared_cap_one_ring():
    d = s1.doc(SCOPE["rings: a box top inside a cylinder"], domain=(0, 4, 0, 3, 0, 2), background="bg",
               size="0.25 mm")
    (info,) = [x for x in build_mesh3d(d).diagnostics if x.code == "I-SURFACE-SAMPLED"]
    assert "ring z levels 0, 1000000000, 2000000000 pm" in info.message
    d = s1.doc(SCOPE["stacked cap to cap"], domain=(0, 4, 0, 3, 0, 2), background="bg", size="0.25 mm")
    result = build_mesh3d(d)
    infos = [x for x in result.diagnostics if x.code == "I-SURFACE-SAMPLED"]
    assert len(infos) == 2
    assert all("ring z levels 0, 1000000000, 2000000000 pm" in x.message for x in infos)   # one side, one ring
    (shared,) = [f for f in result.complex.faces if f.kind == "plane" and f.coord == 10 ** 9]
    assert shared.provenance == {"lo.top", "hi.bottom"}
    assert {shared.minus_region, shared.plus_region} == {"lo", "hi"}
    assert sorted(result.mesh.interfaces) == [("background", "hi"), ("background", "lo"), ("hi", "lo")]


def test_each_sampled_surface_is_reported_with_its_sampling():
    d = s1.doc(SCOPE["a sphere in a cylinder"], domain=(0, 4, 0, 3, 0, 2), background="bg", size="0.25 mm")
    infos = {x.path: x.message for x in build_mesh3d(d).diagnostics if x.code == "I-SURFACE-SAMPLED"}
    cyl, sph = infos["geometry.components.c.features[0]"], infos["geometry.components.c.features[1]"]
    for piece in ("via.side: cylinder sampled by meshloom builder.cylinder_side", f"meshloom {meshloom.__version__}",
                  meshloom.kernel_version(), "centre (2000000000, 1500000000) pm, r = 750000000 pm",
                  "z = 0 to 2000000000 pm", "h_s = 250000000 pm", "m = 24 points per ring", "ring z levels",
                  "sagitta bound r(1 - cos(pi/m))", "measured V5 deviation"):
        assert piece in cyl, piece
    for piece in ("s.surface: sphere sampled by meshloom builder.sphere_patch", "r = 375000000 pm",
                  "h_s = 250000000 pm", f"frequency n = {builder.sphere_frequency(0.375e-3, 0.25e-3)}",
                  "measured V5 deviation"):
        assert piece in sph, piece


def test_the_sampling_size_is_the_smaller_region_size_on_the_two_sides():
    feats = [_box("blk", 0, 4, 0, 3, 0, 2, "m1"), {**_cyl("via", 2, 1.5, 0.75, 0, 2, "cu"), "element_size": "0.125 mm"}]
    d = s1.doc(feats, domain=(0, 4, 0, 3, 0, 2), background="bg", size="0.25 mm")
    (info,) = [x for x in build_mesh3d(d).diagnostics if x.code == "I-SURFACE-SAMPLED"]
    assert "h_s = 125000000 pm" in info.message
    assert f"m = {builder.circle_segments(0.75e-3, 0.125e-3)} points per ring" in info.message


# ----------------------------------------------------------------------------- the formerly staged rows
#
# test_geometry_engine3d_curved.py's staged documents that slice 5 takes, in m.

STAGED_NOW = {
    "cylinder with a box": ([{"name": "core", "type": "box", "xmin": -0.5, "xmax": 0.5, "ymin": -0.5, "ymax": 0.5,
                              "zmin": 0, "zmax": 0.5, "material": "Cu"},
                             {"name": "via", "type": "cylinder", "cx": 0, "cy": 0, "r": 0.3, "zmin": 0, "zmax": 1,
                              "material": "Cu"}], "FR4"),
    "short cylinder": ([{"name": "via", "type": "cylinder", "cx": 0, "cy": 0, "r": 0.3, "zmin": 0, "zmax": 0.5,
                         "material": "Cu"}], "FR4"),
    "two cylinders": ([{"name": "via", "type": "cylinder", "cx": 0, "cy": 0, "r": 0.3, "zmin": 0, "zmax": 1,
                        "material": "Cu"},
                       {"name": "v2", "type": "cylinder", "cx": 0.6, "cy": 0, "r": 0.1, "zmin": 0, "zmax": 1,
                        "material": "Cu"}], "FR4"),
    "off-centre nested spheres": ([{"name": "ball", "type": "sphere", "cx": 0, "cy": 0, "cz": 0.5, "r": 0.4,
                                    "material": "Cu"},
                                   {"name": "b2", "type": "sphere", "cx": 0.1, "cy": 0, "cz": 0.5, "r": 0.1,
                                    "material": "Cu"}], None),
}


@pytest.mark.parametrize("case", sorted(STAGED_NOW))
def test_formerly_staged_configurations_mesh(case):
    feats, bg = STAGED_NOW[case]
    d = s1.doc(feats, unit="m", domain=(-1, 1, -1, 1, 0, 1), background=bg, size="0.2 m")
    result = build_mesh3d(d)
    assert result.complex.curved and len(result.mesh.tets) > 0
    assert s1.v1_bad(result.mesh) == 0 and s1.check_v2(result)
    assert worst_v5(result, d) <= 1e-15
    names = {x.path for x in result.diagnostics if x.code == "I-SURFACE-SAMPLED"}
    assert names == {f"geometry.components.c.features[{i}]" for i, f in enumerate(feats) if f["type"] != "box"}


# ----------------------------------------------------------------------------- G6: refusals

def _refusal(feats, bg="FR4", *, domain=(-1, 1, -1, 1, 0, 1), mesh=None):
    d = s1.doc(feats, unit="m", domain=domain, background=bg, size="0.2 m")
    if mesh:
        d["mesh"].update(mesh)
    with pytest.raises(GeometryError) as err:
        build_mesh3d(d)
    return err.value


CORE = {"name": "core", "type": "box", "xmin": -0.5, "xmax": 0.5, "ymin": -0.5, "ymax": 0.5, "zmin": 0, "zmax": 0.5,
        "material": "Cu"}
VIA = {"name": "via", "type": "cylinder", "cx": 0, "cy": 0, "r": 0.3, "zmin": 0, "zmax": 1, "material": "Al"}
BALL = {"name": "ball", "type": "sphere", "cx": 0, "cy": 0, "cz": 0.5, "r": 0.2, "material": "Al"}
HALF_A = {"name": "a", "type": "box", "xmin": -1, "xmax": 0, "ymin": -1, "ymax": 1, "zmin": 0, "zmax": 0.5,
          "material": "Cu", "region": "slab"}
HALF_B = {**HALF_A, "name": "b", "xmin": 0, "xmax": 1}
TRAP = {"name": "tz", "type": "extrude", "profile": {"type": "trapezoid", "cx": -0.7, "y": -0.5, "w": 0.4, "w_top": 0.2,
                                                     "h": 0.5}, "zmin": 0, "zmax": 0.5, "material": "Cu"}
TRI = {"name": "tri", "type": "extrude", "profile": {"type": "polygon", "points": [[-1, -1], [-0.5, -1], [-1, -0.5]]},
       "zmin": 0, "zmax": 0.5, "material": "Cu"}
SLOPED = ("extrude '{name}' has a {t} profile; beside a cylinder or sphere that meshloom's builder shapes do not cover, "
          "a 3d component takes only boxes, slab layers and rect extrudes")
G6 = {
    "a cylinder crossing a box side": ([CORE, {**VIA, "cx": 0.5, "r": 0.2}], 1,
                                       "cylinder 'via' crosses the side core.x1 between z = 0 and 0.5 m; a cylinder "
                                       "must lie inside or outside every side it spans"),
    "a cylinder touching a box side": ([CORE, {**VIA, "cx": 0.7, "r": 0.2}], 1,
                                       "cylinder 'via' touches core.x1 at one line; move it inside or away"),
    "a cap partly on a face": ([CORE, {**VIA, "cx": 0.5, "r": 0.2, "zmin": 0.5}], 1,
                               "cap via.bottom lies partly on core.z1; a cap lies inside one face or on none"),
    "two cylinders crossing": ([VIA, {**VIA, "name": "v2", "cx": 0.4, "r": 0.2}], 1,
                               "cylinders 'via' and 'v2' cross between z = 0 and 1 m; they must be disjoint, nested or "
                               "stacked cap to cap"),
    "two caps partly on each other": ([{**VIA, "zmax": 0.5}, {**VIA, "name": "v2", "cx": 0.4, "r": 0.2, "zmin": 0.5}],
                                      1, "cap v2.bottom lies partly on via.top; a cap lies inside one face or on none"),
    "a sphere on a box face": ([CORE, BALL], 1,
                               "sphere 'ball' touches or crosses core.z1; a sphere lies strictly inside one region"),
    "a sphere containing a box": ([{**CORE, "xmin": -0.1, "xmax": 0.1, "ymin": -0.1, "ymax": 0.1, "zmin": 0.4,
                                    "zmax": 0.6}, {**BALL, "r": 0.45}], 1,
                                  "sphere 'ball' contains 'core'; stage 5 takes spheres inside one region only"),
    "a sphere on a cylinder side": ([VIA, {**BALL, "cx": 0.3, "r": 0.1}], 1,
                                    "sphere 'ball' touches or crosses via.side; a sphere lies strictly inside one "
                                    "region"),
    "a prism inside a disk (not taken yet)": ([{**CORE, "xmin": -0.1, "xmax": 0.1, "ymin": -0.1, "ymax": 0.1}, VIA], 1,
                                              "box 'core' lies inside cylinder 'via''s disk; a prism inside a cylinder "
                                              "is not taken yet"),
    "a disk across a joint of one region (not taken yet)": ([HALF_A, HALF_B, VIA], 2,
                                                            "cylinder 'via' lies across the joint of 'a' and 'b', which "
                                                            "share the region 'slab'; a cylinder across two prisms of "
                                                            "one region is not taken yet"),
    "a sphere across a joint of one region (not taken yet)": ([HALF_A, HALF_B, {**BALL, "cz": 0.25, "r": 0.1}], 2,
                                                              "sphere 'ball' lies across the joint of 'a' and 'b', which "
                                                              "share the region 'slab'; a sphere across two prisms of "
                                                              "one region is not taken yet"),
    "a trapezoid extrude beside a cylinder": ([TRAP, VIA], 0, SLOPED.format(name="tz", t="trapezoid")),
    "a polygon extrude beside a sphere": ([TRI, {**BALL, "cz": 0.75}], 0, SLOPED.format(name="tri", t="polygon")),
}


@pytest.mark.parametrize("case", sorted(G6))
def test_g6_each_refusal_has_its_code_path_and_names(case):
    feats, index, message = G6[case]
    e = _refusal(feats)
    assert e.code == "E-3D-COMBINATION", (case, e.code, str(e))
    assert e.path == f"geometry.components.c.features[{index}]", (case, e.path)
    assert str(e) == message


# The documents that crashed (KeyError, RegionError, IndexError) before the sloped-prism refusal, in the
# G1 domain (mm); each now gets that refusal, from build_mesh3d and from display_shapes3d alike.
_CYL_G1 = _cyl("via", 2, 1.5, 0.4, 0, 2, "cu")
SLOPED_CRASHES = {
    "a triangle beside a cylinder": ([{"name": "tri", "type": "extrude", "profile": {"type": "polygon", "points": [
        [0, 0], [1, 0], [0, 1]]}, "zmin": 0, "zmax": 1, "material": "m1"}, _CYL_G1], "tri", "polygon"),
    "a trapezoid around a cylinder": ([{"name": "tz", "type": "extrude", "profile": {
        "type": "trapezoid", "cx": 2, "y": 0, "w": 4, "w_top": 3, "h": 3}, "zmin": 0, "zmax": 1, "material": "m1"},
        _CYL_G1], "tz", "trapezoid"),
    "a triangle beside concentric spheres": ([{"name": "tri", "type": "extrude", "profile": {
        "type": "polygon", "points": [[0, 0], [1, 0], [0, 1]]}, "zmin": 0, "zmax": 1, "material": "m1"},
        _sph("s", 3, 1.5, 1, 0.4, "ms"), _sph("s2", 3, 1.5, 1, 0.2, "mt")], "tri", "polygon"),
}


@pytest.mark.parametrize("case", sorted(SLOPED_CRASHES))
def test_g6_the_sloped_prism_documents_that_crashed_are_refused_by_name(case):
    feats, name, t = SLOPED_CRASHES[case]
    d = s1.doc(feats, domain=(0, GRID[0], 0, GRID[1], 0, GRID[2]), background="bg", size="0.25 mm")
    from simcase import display_shapes3d, parse_geometry
    for path in (lambda: build_mesh3d(d), lambda: display_shapes3d(parse_geometry(d))):
        with pytest.raises(GeometryError) as err:
            path()
        assert err.value.code == "E-3D-COMBINATION" and err.value.path == "geometry.components.c.features[0]", case
        assert str(err.value) == SLOPED.format(name=name, t=t)


@pytest.mark.parametrize("x, w", [(0, 1.5), (2, 2)])
def test_a_rect_extrude_beside_a_cylinder_meshes_against_the_oracle(x, w, record_property):
    """A rect extrude apart from (x 0) and around (x 2) a cylinder; the oracle reads it as the equal box."""
    rect = {"name": "r", "type": "extrude", "profile": {"type": "rect", "x": x, "y": 0.5, "w": w, "h": 2},
            "zmin": 0, "zmax": 1, "material": "m1"}
    via = _cyl("via", 3, 1.5, 0.4, 0, 2, "cu")
    d = s1.doc([rect, via], domain=(0, GRID[0], 0, GRID[1], 0, GRID[2]), background="bg", size="0.25 mm")
    result = build_mesh3d(d)
    met = g1c_metrics(result, [_box("r", x, x + w, 0.5, 2.5, 0, 1, "m1"), via], "bg")
    for key, value in met.items():
        record_property(key, value)
    assert met["wrong"] == 0 and met["wrong2"] == 0 and met["convex"]
    assert met["b1_ratio"] <= 1 and met["b2"] <= 1e-12
    assert s1.v1_bad(result.mesh) == 0 and s1.check_v2(result)


def test_a_cylinder_crossing_a_rect_extrude_names_the_extrude_side():
    """Slice 2's side names (contract A4: left, right, y0, y1), not a box's."""
    rect = {"name": "r", "type": "extrude", "profile": {"type": "rect", "x": 2, "y": 0.5, "w": 1, "h": 2},
            "zmin": 0, "zmax": 1, "material": "m1"}
    d = s1.doc([rect, _cyl("via", 3, 1.5, 0.4, 0, 2, "cu")], domain=(0, GRID[0], 0, GRID[1], 0, GRID[2]),
               background="bg", size="0.25 mm")
    with pytest.raises(GeometryError) as err:
        build_mesh3d(d)
    assert err.value.code == "E-3D-COMBINATION" and err.value.path == "geometry.components.c.features[1]"
    assert str(err.value) == ("cylinder 'via' crosses the side r.right between z = 0 and 1 mm; a cylinder must lie "
                              "inside or outside every side it spans")


def test_g6_footprint_layers_with_a_cylinder_stay_refused():
    feats = [{"name": "stack", "type": "layers", "z0": 0, "layers": [{"name": "sub", "thickness": 1, "footprint": "plan"}]},
             {**VIA, "cx": 5, "cy": 5, "r": 1}]
    d = s1.doc(feats)
    d["geometry"]["components"]["plan"] = {"dimension": "2d", "length_unit": "mm", "depth": None,
                                           "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10},
                                           "background": {"material": "FR4"},
                                           "features": [{"name": "pad", "type": "rect", "x": 1, "y": 1, "w": 2,
                                                         "h": 2, "material": "Cu"}]}
    with pytest.raises(GeometryError) as err:
        build_mesh3d(d, "c")
    assert err.value.code == "E-3D-COMBINATION" and err.value.path == "geometry.components.c.features[0]"
    assert str(err.value) == ("layers 'stack' has footprint layers; beside a cylinder or sphere that meshloom's "
                              "builder shapes do not cover, a 3d component takes only boxes, slab layers and rect "
                              "extrudes")


def test_g6_controls_selections_and_tags_are_refused_with_a_sampled_surface():
    e = _refusal([CORE, {**VIA, "r": 0.2}], mesh={"controls": [{"select": "via", "element_size": "0.1 m"}]})
    assert e.code == "E-3D-COMBINATION" and e.path == "mesh.controls[0]"
    assert "takes element sizes on features and the background only" in str(e)


def test_g6_a_gap_below_the_mesher_tolerance_is_refused_naming_the_later_feature():
    gap = 3e-8 * math.sqrt(2 * 2 ** 2 + 1) / 2          # half the tolerance of the [-1, 1]^2 x [0, 1] diagonal
    e = _refusal([CORE, {**VIA, "cx": 0.5 + 0.2 + gap, "r": 0.2}])
    assert e.code == "E-CONTRACT" and e.path == "geometry.components.c"
    assert "feature 'via' is" in str(e) and "below the mesher tolerance 3e-08" in str(e)


def test_a_cylinder_end_and_a_box_value_that_round_to_one_double_are_refused_with_both_values():
    """A cylinder end and a box's z that are distinct in pm but round to one metre double are refused,
    naming both parts and giving both values as written, in the component's length unit."""
    d = {"openphysics": "0.3", "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "pm",
        "domain": {"xmin": 0, "xmax": 1e15, "ymin": 0, "ymax": 1e15, "zmin": 0, "zmax": 9007000000000000},
        "background": {"material": "air"},
        "features": [
            {"name": "slab", "type": "box", "xmin": 0, "xmax": 1e15, "ymin": 0, "ymax": 1e15,
             "zmin": 0, "zmax": 9000000000000002, "material": "Si"},
            {"name": "via", "type": "cylinder", "cx": 5e14, "cy": 5e14, "r": 2e14,
             "zmin": 0, "zmax": 9000000000000001, "material": "Cu"}]}}},
        "mesh": {"element_size": "1 km"}}
    with pytest.raises(GeometryError) as err:
        build_mesh3d(d, "c")
    assert (err.value.code, err.value.path) == ("E-3D-COMBINATION", "geometry.components.c.features[1]")
    assert str(err.value) == ("via.top and slab.z1 round to the same coordinate 9000.000000000002 m "
                              "(z = 9000000000000001 pm and 9000000000000002 pm)")


def test_evaluate_and_display_return_the_curved_complex():
    # refused with the staging words until slice 5-display
    from simcase import display_complex3d, parse_geometry
    from simcase.geometry_engine3d import evaluate3d
    d = s1.doc(STAGED_NOW["short cylinder"][0], unit="m", domain=(-1, 1, -1, 1, 0, 1), background="FR4", size="0.2 m")
    for cx in (display_complex3d(parse_geometry(d)), evaluate3d(parse_geometry(d))):
        assert cx.curved and cx.component == "c" and "via" in cx.region_names()


# ----------------------------------------------------------------------------- heat: P6 (main), X1 (reported)
#
# P6: coax E6 in m, cylinders a = 0.5 (void), b = 0.75, c = 1 over z in [0, 1] (caps on the domain z faces,
# insulated), k1 = 1 W/(m K) on (a, b), k2 = 4 on (b, c); T = 301 K on the inner surface, 300 K on the outer.
# Q = 2 pi L dT / (ln(b/a)/k1 + ln(c/b)/k2). e_Q = |Q_h - Q| / Q (Q_h the reaction on the inner surface); its
# least-squares slope against the inner ring chord s = 2 pi a / m at h {0.2, 0.1, 0.05} >= 1.5, and
# e_Q(0.05) <= 1e-2.

A_IN, B_MID, C_OUT, K1, K2, L_COAX = 0.5, 0.75, 1.0, 1.0, 4.0, 1.0
Q_E6 = 2 * math.pi * L_COAX / (math.log(B_MID / A_IN) / K1 + math.log(C_OUT / B_MID) / K2)


def e6(h):
    comp = {"dimension": "3d", "length_unit": "m",
            "domain": {"xmin": -1.25, "xmax": 1.25, "ymin": -1.25, "ymax": 1.25, "zmin": 0, "zmax": L_COAX},
            "background": {"material": None},
            "features": [_cyl("cc", 0, 0, C_OUT, 0, L_COAX, "k2"), _cyl("cb", 0, 0, B_MID, 0, L_COAX, "k1"),
                         _cyl("ca", 0, 0, A_IN, 0, L_COAX, None)]}
    return {"openphysics": "0.3", "name": "coax E6", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"k1": {"thermal_conductivity": f"{K1} W/(m K)"},
                          "k2": {"thermal_conductivity": f"{K2} W/(m K)"}},
            "physics": {"heat": {"type": "thermal.steady3d",
                                 "prescribed_temperature": {"ca.side": "301 K", "cc.side": "300 K"}}},
            "mesh": {"element_size": f"{h} m"}}


def e6_direct(h):
    from galerkin.thermal3d import solve_steady_heat_3d
    built = build_mesh3d(e6(h))
    fixed = {}
    for name, value in (("ca.side", 301.0), ("cc.side", 300.0)):
        for n in np.unique(built.provenance_faces[name]).tolist():
            fixed[n] = value
    solution = solve_steady_heat_3d(built.mesh, thermal_conductivity={"cb": K1, "cc": K2},
                                    prescribed_temperature=dict(sorted(fixed.items())))
    q = float(np.asarray(solution.reaction_heat_rate)[np.unique(built.provenance_faces["ca.side"])].sum())
    (info,) = [d for d in built.diagnostics if d.path == "geometry.components.c.features[2]"]
    m = int(re.search(r"m = (\d+) points per ring", info.message).group(1))
    return built, solution, q, m


def test_the_heat_kind_takes_the_general_route_and_equals_the_direct_path():
    import copy
    from simcase import Document, run
    built, solution, q, m = e6_direct(0.2)
    result = run(Document.from_dict(copy.deepcopy(e6(0.2))), verbose=False)
    assert result.route == "meshloom"
    assert result.mesh.nodes.tobytes() == built.mesh.nodes.tobytes()
    t_kind, t_direct = np.asarray(result.temperature), np.asarray(solution.temperature)
    assert np.max(np.abs(t_kind - t_direct)) <= 1e-12 * np.max(np.abs(t_direct))
    print(f"E6 h=0.2: m {m}, Q_h {q:.10g} W, Q {Q_E6:.10g} W, e_Q {abs(q - Q_E6) / Q_E6:.3e}")


if FULL:
    def test_p6_coax_heat_rate_converges(record_property):
        rows = []
        for h in (0.2, 0.1, 0.05):
            built, _, q, m = e6_direct(h)
            rows.append((h, m, 2 * math.pi * A_IN / m, len(built.mesh.tets), q, abs(abs(q) - Q_E6) / Q_E6))
        for h, m, s, n, q, e in rows:
            print(f"P6 h={h}: m {m}, s {s:.4g} m, {n} tetrahedra, Q_h {q:.10g} W, Q {Q_E6:.10g} W, e_Q {e:.3e}")
        slope = float(np.polyfit(np.log([r[2] for r in rows]), np.log([r[5] for r in rows]), 1)[0])
        print(f"P6 slope of e_Q against s: {slope:.3f}")
        for h, m, s, n, q, e in rows:
            record_property(f"h{h}", f"m {m}, s {s:.4g} m, {n} tetrahedra, Q_h {q:.10g} W, e_Q {e:.3e}")
        record_property("slope", f"{slope:.3f}")
        assert slope >= 1.5 and rows[-1][5] <= 1e-2

    def test_x1_a_via_through_two_layers_extrude_route_against_the_meshloom_route(record_property):
        """Reported, not gated: Q through a copper via (r 0.3, k 100) in a two-layer stack (k 1 and 10, 0.5 m
        each) over [-1, 1]^2, T 300 K on z0 and 301 K on z1, at h 0.1: meshine.extrude of a footprint with the
        circle against the meshloom route (slab layers and a cylinder)."""
        from galerkin import from_mesher
        from galerkin.thermal3d import solve_steady_heat_3d
        from meshine import Circle, Domain, box_sides, extrude, generate, rectangle
        h, r = 0.1, 0.3
        kappa = {"l1": 1.0, "l2": 10.0, "cu": 100.0}
        comp_feats = [{"name": "stack", "type": "layers", "z0": 0, "layers": [
            {"name": "a", "thickness": 0.5, "material": "l1"}, {"name": "b", "thickness": 0.5, "material": "l2"}]},
            _cyl("via", 0, 0, r, 0, 1, "cu")]
        built = build_mesh3d(s1.doc(comp_feats, unit="m", domain=(-1, 1, -1, 1, 0, 1), background="l1",
                                    size=f"{h} m"))
        (info,) = [d for d in built.diagnostics if d.code == "I-SURFACE-SAMPLED"]
        m = int(re.search(r"m = (\d+) points per ring", info.message).group(1))

        def q_of(mesh, z0_nodes, z1_nodes, kap):
            fixed = {**{n: 300.0 for n in z0_nodes}, **{n: 301.0 for n in z1_nodes}}
            sol = solve_steady_heat_3d(mesh, thermal_conductivity=kap, prescribed_temperature=dict(sorted(fixed.items())))
            return float(np.asarray(sol.reaction_heat_rate)[sorted(z1_nodes)].sum())

        mesh = built.mesh
        q_loom = q_of(mesh, np.unique(mesh.tagged_faces["z0"]).tolist(), np.unique(mesh.tagged_faces["z1"]).tolist(),
                      {n: kappa[{"background": "l1", "l1": "l1", "l2": "l2", "via": "cu"}[n]] for n in mesh.region_names})
        plate = Domain(size=h)
        plate.add_region("plate", rectangle(-1, -1, 1, 1), holes=[Circle((0.0, 0.0), r, m)])
        plate.add_region("via", Circle((0.0, 0.0), r, m))
        footprint = generate(plate, box_sides(-1, 1, -1, 1))
        ext = from_mesher(extrude(footprint, [0.0, 0.5, 1.0], {"plate": ["l1", "l2"], "via": ["cu", "cu"]}, size=h))
        q_ext = q_of(ext, np.unique(ext.boundary["z0"]).tolist(), np.unique(ext.boundary["z1"]).tolist(),
                     {n: kappa[n] for n in ext.region_names})
        print(f"X1 h={h}: m {m}; meshloom Q {q_loom:.10g} W ({len(mesh.tets)} tetrahedra); extrude Q {q_ext:.10g} W "
              f"({len(ext.tets)} tetrahedra); relative difference {abs(q_loom - q_ext) / abs(q_ext):.3e}")
        record_property("x1", f"m {m}; meshloom Q {q_loom:.10g} W ({len(mesh.tets)} tetrahedra); extrude Q "
                                 f"{q_ext:.10g} W ({len(ext.tets)} tetrahedra); relative difference "
                                 f"{abs(q_loom - q_ext) / abs(q_ext):.3e}")
        assert q_loom > 0 and q_ext > 0


def test_a_general_curved_mesh_reads_back_from_its_arrays_and_solves_alike():
    """mesh3d_to_arrays / mesh3d_from_arrays on the general route: the read-back result carries the exact
    CurvedComplex3D rebuilt from the document, and thermal.steady3d solved on it equals simcase.run."""
    import copy
    from simcase import Document, mesh3d_from_arrays, mesh3d_to_arrays, run
    from simcase.thermal3d import solve_thermal3d
    d = e6(0.2)
    built = build_mesh3d(d)
    back = mesh3d_from_arrays(mesh3d_to_arrays(built, d), d)
    assert back.complex.curved and back.complex.component == "c"
    assert len(back.complex.faces) == len(built.complex.faces)
    assert back.mesh.nodes.tobytes() == built.mesh.nodes.tobytes()
    ran = run(Document.from_dict(copy.deepcopy(d)), verbose=False)
    solved = solve_thermal3d(Document.from_dict(copy.deepcopy(d)), back, verbose=False)
    assert np.asarray(solved.temperature).tobytes() == np.asarray(ran.temperature).tobytes()


@pytest.mark.parametrize("case", ["below the tolerance", "all void"])
def test_check_refuses_what_build_mesh3d_refuses_before_the_hand_off(case):
    """``geometry_curved3d.check``, the pre-mesh checks prepare runs and display calls: the same code, path
    and words as build_mesh3d."""
    from simcase import geometry_curved3d as curved
    from simcase import parse_geometry
    gap = 3e-8 * math.sqrt(2 * 2 ** 2 + 1) / 2
    feats, bg = {"below the tolerance": ([CORE, {**VIA, "cx": 0.5 + 0.2 + gap, "r": 0.2}], "FR4"),
                 "all void": ([{**VIA, "material": None}], None)}[case]
    d = s1.doc(feats, unit="m", domain=(-1, 1, -1, 1, 0, 1), background=bg, size="0.2 m")
    with pytest.raises(GeometryError) as built:
        build_mesh3d(d)
    comp = parse_geometry(d).components["c"]
    A, cx = curved.analyse(comp, {"controls": [], "size": None, "element_count_limit": 0})
    with pytest.raises(GeometryError) as checked:
        curved.check(A, cx, comp)
    assert (checked.value.code, checked.value.path, str(checked.value)) == \
        (built.value.code, built.value.path, str(built.value))
