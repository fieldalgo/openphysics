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


# ---- a hole loop that passes through a vertex twice (the second review, 2026-11-29) ------------------

SLAB = {"name": "s", "type": "layers", "z0": 0, "layers": [{"name": "l", "thickness": 1, "material": "ms"}]}


def poly(name, points, z=(1, 2), material="m"):
    return ex(name, {"type": "polygon", "points": [list(p) for p in points]}, z, material)


def pinched_hole_written() -> dict:
    """The four documents of the second review, as written there. In each, two extrudes touch at one
    vertex, so the cell around them has one hole loop that passes through that vertex twice, beside
    another hole. All four were refused with "internal: a pinched face of the complex has no
    triangulation"."""
    def plate(outer, holes):
        return doc([poly("plate", outer, (0, 1), "mp")] + [poly(n, p, (0, 1), "m" + n[1:]) for n, p in holes],
                   domain=(0, 10, 0, 10, 0, 2.5))
    square = [[1, 1], [9, 1], [9, 9], [1, 9]]
    return {
        "D1": doc([SLAB, poly("p0", [[4.375, 8.125], [5.625, 8.125], [5.0, 8.75]], material="m0"),
                   poly("p8", [[6.25, 8.125], [7.5, 8.125], [6.875, 8.75]], material=None),
                   poly("p16", [[6.875, 7.5], [7.5, 7.5], [7.5, 8.125]], material="m16")], domain=(0, 10, 0, 10, 0, 2.5)),
        "A": plate(square, [("h0", [[3.1282, 2.6124], [3.6178, 2.6124], [3.373, 3.102]]),
                            ("h1", [[2.71873, 2.279754], [2.40073, 2.173754], [2.61273, 1.961754]]),
                            ("h7", [[2.71873, 2.279754], [2.423446, 2.275518], [2.128162, 2.271281],
                                    [2.272135, 2.529123], [2.416108, 2.786965], [2.567419, 2.533359]])]),
        "B": plate([[1, 1], [9, 1], [9, 9], [5, 6], [1, 9]],
                   [("h0", [[5.352, 2.461], [5.706, 2.2486], [6.06, 2.461], [5.706, 2.6734]]),
                    ("h1", [[6.752, 1.699100001], [6.752, 1.6938], [5.98, 1.691]]),
                    ("h4", [[5.706, 2.2486], [5.356, 2.4236], [5.356, 2.0736]])]),
        "C": plate(square, [("h0", [[1.886, 6.8834], [2.464, 6.5944], [2.464, 7.1724]]),
                            ("h2", [[1.412, 6.599], [1.886, 6.3146], [2.36, 6.599], [1.886, 6.8834]]),
                            ("h3", [[8.0546, 4.7002], [8.4406, 4.5072], [8.4406, 4.8932]])]),
    }


def apex_nearest(seed):
    """A slab 0..1 and, on it (z 1..2), two triangles (three in a chain for seed % 3 == 2) that touch
    at one vertex T, placed so that T is the vertex of their hole loop nearest to anything outside
    the loop: T is nearer to a domain corner K than any other vertex of the triangles is to any corner
    or to the lone polygon, and nearer than T is to any of those (asserted exactly here, on a lattice
    of 1/16 mm). So the shortest bridge from that hole ends on the repeated vertex. One lone
    polygon elsewhere is the second hole. Seeds differ by K (the four corners), by a swap of x and y
    (which occurrence of T holds the bridge), and by materials (distinct, shared, void)."""
    rng = random.Random(seed)
    while True:
        a, b = rng.randint(24, 56), rng.randint(24, 56)           # T = K - (a, b) / 16 with K = (10, 10)
        T = (160 - a, 160 - b)
        w1, h1, s1 = rng.randint(6, 20), rng.randint(6, 20), rng.randint(0, 20)
        up = [T, (T[0] - s1, T[1] + h1), (T[0] - w1 - s1, T[1] + h1)] if rng.random() < 0.5 else \
            [(T[0] - w1, T[1]), T, (T[0] - s1, T[1] + h1)]
        w2, h2, s2 = rng.randint(6, 20), rng.randint(6, 20), rng.randint(-10, 20)
        down = [(T[0] - s2 - w2, T[1] - h2), (T[0] - s2, T[1] - h2), T]
        pair = [up, down]
        if seed % 3 == 2:                                         # a chain: a third triangle at down's left corner
            V = down[0]
            w3, h3, s3 = rng.randint(6, 16), rng.randint(6, 16), rng.randint(-8, 16)
            pair.append([(V[0] - s3 - w3, V[1] - h3), (V[0] - s3, V[1] - h3), V])
        if rng.random() < 0.5:                                    # the lone polygon: bottom right, or left
            x, y = rng.randint(120, 144), rng.randint(8, 24)
        else:
            x, y = rng.randint(8, 32), rng.randint(8, 136)
        lone = [(x, y), (x + 8, y), (x + 4, y + 8)]
        corners = [(0, 0), (160, 0), (160, 160), (0, 160)]
        mine = [p for t in pair for p in t if p != T]
        if any(not (4 <= c <= 156) for p in mine + lone for c in p):
            continue

        def d2(p, q):
            return (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2
        best = d2(T, (160, 160))
        if all(d2(p, q) > best for p in mine for q in corners + lone) and \
                all(d2(T, q) > best for q in corners[:2] + corners[3:] + lone) and \
                all(d2(p, q) > 16 for p in lone for q in mine + [T]):
            break
    flip_x, flip_y, swap = seed % 2 == 1, (seed // 2) % 2 == 1, (seed // 4) % 2 == 1

    def place(p):
        x, y = (160 - p[0] if flip_x else p[0]), (160 - p[1] if flip_y else p[1])
        x, y = (y, x) if swap else (x, y)
        return [x / 16, y / 16]
    names = [f"a{i}" for i in range(len(pair))]
    mats = [None if rng.random() < 0.15 else ("shared" if rng.random() < 0.2 else "m" + n) for n in names]
    feats = [SLAB] + [poly(n, [place(p) for p in t], (1, 2), m) for n, t, m in zip(names, pair, mats)]
    feats.append(poly("lone", [place(p) for p in lone], (1, 2), "mlone"))
    return doc(feats, domain=(0, 10, 0, 10, 0, 2.5))


#: the shapes of lattice_touch, in lattice steps
LATTICE_SHAPES = ([(0, 0), (1, 0), (0, 1)], [(0, 0), (1, 0), (1, 1)], [(0, 0), (1, 1), (0, 1)], [(1, 0), (1, 1), (0, 1)],
                  [(0, 1), (1, 0), (2, 1), (1, 2)], [(0, 0), (2, 0), (1, 1)], [(0, 0), (1, 1), (0, 2)],
                  [(0, 0), (2, 1), (0, 1)], [(0, 0), (1, 0), (1, 1), (0, 1)], [(0, 0), (2, 0), (2, 1)],
                  [(0, 0), (3, 1), (1, 2)])


def lattice_touch(seed):
    """The family the second review describes (built here from its description, not from its code): a
    slab 0..1; on it n in [4, 3 G] polygon extrudes (z 1..2), each one of LATTICE_SHAPES at a lattice
    offset in [1, G - 3]^2 of a lattice of G in {8, 10, 12, 16, 20} steps over the 10 mm domain, so
    they often touch at vertices and overlap; materials mostly distinct, some shared, some void."""
    rng = random.Random(seed)
    G = rng.choice([8, 10, 12, 16, 20])
    step = 10 / G
    feats = [SLAB]
    for i in range(rng.randint(4, 3 * G)):
        sh = rng.choice(LATTICE_SHAPES)
        ox, oy = rng.randint(1, G - 3), rng.randint(1, G - 3)
        r = rng.random()
        mat = None if r < 0.1 else ("shared" if r < 0.25 else f"m{i}")
        feats.append(poly(f"p{i}", [[(x + ox) * step, (y + oy) * step] for x, y in sh], material=mat))
    return doc(feats, domain=(0, 10, 0, 10, 0, 2.5))


def walls(h):
    """A polygon with 2 h holes for the work count (integers): an outer rectangle, h long thin walls,
    and in the corridor under each wall one small triangle at mid length. For a triangle, the nearest
    vertices are the triangles of the other corridors, all hidden behind the walls, so the search
    for its bridge looks at them all before it finds one it can see. Returns (outer, holes)."""
    length, pitch = 1000 * h, 10
    outer = [(0, 0), (length, 0), (length, pitch * (h + 1)), (0, pitch * (h + 1))]
    holes = []
    for k in range(h):
        y = pitch * (k + 1)
        holes.append([(10, y), (length - 10, y), (length - 10, y + 1), (10, y + 1)])
        holes.append([(length // 2, y - 5), (length // 2 + 2, y - 5), (length // 2 + 1, y - 3)])
    return outer, holes
