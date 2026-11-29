# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Documents with many holes in one face, for the triangulation checks of the 3D complex.

many_holes and plate are the generators of the independent review of slice E1 (2026-11-29),
kept as written there so that its counts can be reproduced: before the fix, Studio's display refused
3, 4, 5, 9, 17 and 16 of the 40 seeds 100-139 of many_holes(n, seed) for n = 2, 3, 4, 5, 8, 12, and
face_triangles3d raised on 1, 6 and 10 of the 40 seeds 0-39 of plate(n, seed) for n = 3, 5, 8
(25 of 40 for n = 16). orient and tri_overlap are the review's exact helpers.
"""
import random
from fractions import Fraction as F

from model3d_fixtures import doc

SLOPED_COUNTS = (2, 3, 4, 5, 8, 12)
SLOPED_SEEDS = tuple(range(100, 140))
PLATE_COUNTS = (2, 3, 5, 8, 16)
PLATE_SEEDS = tuple(range(40))


def ex(name, profile, z=(0, 1), material="m"):
    return {"name": name, "type": "extrude", "profile": profile, "zmin": z[0], "zmax": z[1], "material": material}
def box(name, x0, x1, y0, y1, z0, z1, material="mb", **kw):
    return {"name": name, "type": "box", "xmin": x0, "xmax": x1, "ymin": y0, "ymax": y1, "zmin": z0, "zmax": z1, "material": material, **kw}
def orient(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
def tri_overlap(t1, t2):
    """Exact: do two triangles share interior area? (SAT on open triangles)"""
    def ccw(t):
        return t if orient(*t) > 0 else (t[0], t[2], t[1])
    t1, t2 = ccw(t1), ccw(t2)
    for A, B in ((t1, t2), (t2, t1)):
        for i in range(3):
            a, b = A[i], A[(i + 1) % 3]
            if all(orient(a, b, p) <= 0 for p in B):
                return False
    return True
def many_holes(n, seed, kind="mix", void=False):
    """A slab 0..1 over a 10 x 10 domain and n small extrudes on it at random places (z 1..2)."""
    rng = random.Random(seed)
    feats = [{"name": "stack", "type": "layers", "z0": 0, "layers": [{"name": "a", "thickness": 1, "material": "ma"}]}]
    placed = []; tries = 0
    while len(placed) < n and tries < 20000:
        tries += 1
        cx, cy = F(rng.randint(10, 190), 20), F(rng.randint(10, 190), 20)
        r = F(rng.randint(2, 8), 20)
        if any((cx - a) ** 2 + (cy - b) ** 2 <= (r + c + F(1, 20)) ** 2 for a, b, c in placed):
            continue
        placed.append((cx, cy, r))
    for i, (cx, cy, r) in enumerate(placed):
        k = rng.choice(["tri", "trap", "quad"]) if kind == "mix" else kind
        if k == "tri":
            pts = [[cx - r * F(4, 5), cy - r * F(3, 5)], [cx + r * F(4, 5), cy - r * F(3, 5)], [cx, cy + r]]
            prof = {"type": "polygon", "points": [[float(x), float(y)] for x, y in pts]}
        elif k == "trap":
            prof = {"type": "trapezoid", "cx": float(cx), "y": float(cy - r * F(3, 5)), "w": float(r * F(6, 5)), "w_top": float(r * F(2, 5)), "h": float(r * F(6, 5))}
        else:
            pts = [[cx - r, cy], [cx, cy - r * F(3, 5)], [cx + r, cy], [cx, cy + r * F(3, 5)]]
            prof = {"type": "polygon", "points": [[float(x), float(y)] for x, y in pts]}
        feats.append(ex(f"p{i}", prof, (1, 2) if not void else (0, 1), None if void else f"m{i}"))
    return doc(feats, domain=(0, 10, 0, 10, 0, 2.5))

def plate(n, seed):
    rng = random.Random(seed * 100 + n)
    feats = [box("plate", 0, 10, 0, 10, 0, 1)]; placed = []
    while len(placed) < n:
        x, y = rng.randint(1, 36) / 4, rng.randint(1, 36) / 4
        w, h = rng.randint(1, 3) / 4, rng.randint(1, 3) / 4
        if any(x < a + c + 0.25 and a < x + w + 0.25 and y < b + e + 0.25 and b < y + h + 0.25 for a, b, c, e in placed):
            continue
        placed.append((x, y, w, h))
    for i, (x, y, w, h) in enumerate(placed):
        feats.append(box(f"h{i}", x, x + w, y, y + h, 0, 1, None))
    return doc(feats)


def two_triangles():
    """The review's smallest refused document: two small triangle extrudes in the background, so the
    domain's z0 face around them has two triangular holes."""
    return doc([ex("a", {"type": "polygon", "points": [[8.75, 6.75], [9.25, 6.75], [9, 7.25]]}, material="m1"),
                ex("b", {"type": "polygon", "points": [[6.75, 8.75], [7.25, 8.75], [7, 9.25]]}, material="m2")])


def pinch(extra=("t1", "t3")):
    """A slab layer with two triangles that share an apex (a pinched cell of the slab around them) and
    further triangles: with two or more, the engine's own build refused it before the fix."""
    slab = {"name": "s", "type": "layers", "z0": 0, "layers": [{"name": "l", "thickness": 1, "material": "ms"}]}
    more = {"t1": [[4.75, 8.25], [5.25, 8.25], [5.0, 8.75]], "t2": [[6.75, 5.25], [7.25, 5.25], [7.0, 5.75]],
            "t3": [[8.25, 6.25], [8.75, 6.25], [8.5, 6.75]], "t4": [[3.75, 2.75], [4.25, 2.75], [4.0, 3.25]],
            "t5": [[5.25, 2.75], [5.75, 2.75], [5.5, 3.25]]}
    tri = lambda name, pts: ex(name, {"type": "polygon", "points": pts}, material="m" + name)  # noqa: E731
    return doc([slab, tri("t0", [[7.25, 1.25], [7.75, 1.25], [7.5, 1.75]])] + [tri(n, more[n]) for n in extra]
               + [tri("p", [[7.5, 1.75], [7.75, 2.25], [7.25, 2.25]])])


def pinch_case(seed):
    """A slab, 3 to 6 separated small triangles and one more sharing the first one's apex (seeded)."""
    rng = random.Random(seed)
    slab = {"name": "s", "type": "layers", "z0": 0, "layers": [{"name": "l", "thickness": 1, "material": "ms"}]}
    tri = lambda name, pts, m: ex(name, {"type": "polygon", "points": pts}, material=m)  # noqa: E731
    feats, centres = [slab], []
    for i in range(rng.randint(3, 6)):
        for _ in range(100):
            x, y = rng.randint(2, 17) / 2, rng.randint(2, 17) / 2
            if all(abs(x - a) >= 1 or abs(y - b) >= 1 for a, b in centres):
                break
        centres.append((x, y))
        feats.append(tri(f"t{i}", [[x - .25, y - .25], [x + .25, y - .25], [x, y + .25]], f"m{i}"))
    x, y = centres[0]
    feats.append(tri("p", [[x, y + .25], [x + .25, y + .75], [x - .25, y + .75]], "mp"))
    return doc(feats)
