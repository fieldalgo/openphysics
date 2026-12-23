# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""PLCs of worker protocol 5 and PLC version 2 (cad_document_v6.md section 8), built by hand.

The server's tests mesh and solve on these before the worker writes them: axis-aligned boxes, a contact
imprinted as a hole loop in one face and a facet shared by both bodies, and a cylinder whose wall is
sampled into locked triangles on the exact surface. Every measure is exact (box volumes, face areas,
the cylinder's exact volume and wall area), as the worker reports them.
"""
import math

import numpy as np


class Builder:
    def __init__(self):
        self.vertices, self.index = [], {}
        self.facets, self.tags, self.locked = [], [], []
        self.bodies, self.contacts, self.curved = [], [], []
        self.holes = []                     # PLC v2 holes: one point inside each cavity

    def v(self, p):
        p = tuple(float(c) for c in p)
        if p not in self.index:
            self.index[p] = len(self.vertices)
            self.vertices.append(p)
        return self.index[p]

    def facet(self, tag, outer, holes=(), locked=False):
        self.facets.append([[self.v(p) for p in outer]] + [[self.v(p) for p in h] for h in holes])
        self.tags.append(tag)
        if locked:
            self.locked.append(len(self.facets) - 1)

    def body(self, body, volume, lo, hi, faces, seed):
        """faces: [(reference, area_mm2, exposed_area_mm2 or None)]"""
        table = [dict(index=i, reference=ref, area_mm2=a, **({} if e is None else {"exposed_area_mm2": e}),
                      surface="plane", centroid_mm=[0, 0, 0], kelvin=None, sources=[])
                 for i, (ref, a, e) in enumerate(faces)]
        self.bodies.append(dict(id=body, measure=dict(volume=volume, bbox=dict(min=list(lo), max=list(hi))),
                                face_table=table, seed=list(seed)))

    def solid(self):
        bodies = [{k: v for k, v in b.items() if k != "seed"} for b in self.bodies]
        return dict(ok=True, protocol=5, kernel_commit="test", bodies=bodies, contacts=self.contacts,
                    plc=dict(version=2, vertices_mm=[list(p) for p in self.vertices], facets=self.facets,
                             tags=self.tags, locked=self.locked,
                             regions=[dict(body=b["id"], seed_mm=b["seed"]) for b in self.bodies],
                             curved=self.curved, **({"holes": self.holes} if self.holes else {})))


def box_faces(lo, hi):
    """The six faces of an axis-aligned box as (name, outward loop): bottom, top, then the four sides."""
    (x0, y0, z0), (x1, y1, z1) = lo, hi
    return [("bottom", [(x0, y0, z0), (x0, y1, z0), (x1, y1, z0), (x1, y0, z0)]),
            ("top", [(x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1)]),
            ("front", [(x0, y0, z0), (x1, y0, z0), (x1, y0, z1), (x0, y0, z1)]),
            ("right", [(x1, y0, z0), (x1, y1, z0), (x1, y1, z1), (x1, y0, z1)]),
            ("back", [(x1, y1, z0), (x0, y1, z0), (x0, y1, z1), (x1, y1, z1)]),
            ("left", [(x0, y1, z0), (x0, y0, z0), (x0, y0, z1), (x0, y1, z1)])]


def _area(loop):
    p = np.asarray(loop, dtype=float)
    return float(np.linalg.norm(sum(np.cross(p[i], p[(i + 1) % len(p)]) for i in range(len(p)))) / 2)


def add_box(b, body, lo, hi, covered=None):
    """A box body. ``covered`` maps a face name to (hole loop, contact tag): that face gets the loop as
    a hole and the contact facet is added once, by the first body (the caller adds the contact)."""
    covered = covered or {}
    faces = []
    for name, loop in box_faces(lo, hi):
        ref = f"{body}/box/{name}"
        if name in covered:
            hole, _ = covered[name]
            if abs(_area(hole) - _area(loop)) < 1e-12:      # wholly covered: no exposed facet
                faces.append((ref, _area(loop), 0.0))
                continue
            b.facet(ref, loop, holes=[hole[::-1]])
            faces.append((ref, _area(loop), _area(loop) - _area(hole)))
        else:
            b.facet(ref, loop)
            faces.append((ref, _area(loop), None))
    vol = float(np.prod(np.subtract(hi, lo)))
    b.body(body, vol, lo, hi, faces, seed=(np.add(lo, hi) / 2).tolist())


def stacked(top_lo=(2, 2), top_hi=(8, 8), side=True):
    """Body A: [0,10]²×[0,5]; body B on A's top over [top_lo, top_hi]×[5,8]; with ``side``, body C:
    [10,15]×[0,10]×[5,8], which meets A only along the edge x = 10, z = 5."""
    b = Builder()
    (x0, y0), (x1, y1) = top_lo, top_hi
    square = [(x0, y0, 5), (x1, y0, 5), (x1, y1, 5), (x0, y1, 5)]
    add_box(b, "A", (0, 0, 0), (10, 10, 5), covered={"top": (square, "~A|B")})
    # B's bottom is wholly the contact: no exposed facet (exposed area 0)
    faces = []
    for name, loop in box_faces((x0, y0, 5), (x1, y1, 8)):
        ref = f"B/box/{name}"
        if name == "bottom":
            faces.append((ref, _area(loop), 0.0))
            continue
        b.facet(ref, loop)
        faces.append((ref, _area(loop), None))
    b.facet("~A|B", square)
    b.body("B", (x1 - x0) * (y1 - y0) * 3, (x0, y0, 5), (x1, y1, 8), faces, seed=((x0 + x1) / 2, (y0 + y1) / 2, 6.5))
    b.contacts.append(dict(bodies=["A", "B"], tag="~A|B", area_mm2=_area(square),
                           faces=[["A/box/top", "B/box/bottom"]]))
    if side:
        add_box(b, "C", (10, 0, 5), (15, 10, 8))
    return b.solid()


def cylinder(r=5.0, height=10.0, n=None, h=None, body="body3"):
    """One cylinder body: two planar caps whose loops carry the rim samples, and a wall of locked
    triangles with every vertex on the exact surface. ``n`` segments, or as many as keep each chord
    no longer than ``h``."""
    if n is None:
        n = max(3, math.ceil(math.pi / math.asin(min(1.0, h / (2 * r)))))
    layers = max(1, math.ceil(height / (2 * r * math.sin(math.pi / n)))) if h else 1
    b = Builder()
    ring = lambda z: [(r * math.cos(2 * math.pi * i / n), r * math.sin(2 * math.pi * i / n), z) for i in range(n)]
    zs = [height * k / layers for k in range(layers + 1)]
    wall = f"{body}/extrude2/sketch1/side/rim"
    b.facet(f"{body}/extrude2/sketch1/start", ring(0)[::-1])
    b.facet(f"{body}/extrude2/sketch1/end", ring(height))
    for k in range(layers):
        lo, hi = ring(zs[k]), ring(zs[k + 1])
        for i in range(n):
            j = (i + 1) % n
            b.facet(wall, [lo[i], lo[j], hi[j]], locked=True)
            b.facet(wall, [lo[i], hi[j], hi[i]], locked=True)
    sagitta = r * (1 - math.cos(math.pi / n))
    b.curved.append(dict(tag=wall, deviation_mm=sagitta))
    faces = [(f"{body}/extrude2/sketch1/start", math.pi * r * r, None),
             (f"{body}/extrude2/sketch1/end", math.pi * r * r, None),
             (wall, 2 * math.pi * r * height, None)]
    b.body(body, math.pi * r * r * height, (-r, -r, 0), (r, r, height), faces, seed=(0, 0, height / 2))
    return b.solid()


def hollow_box(body="A", holes=True):
    """A 20 mm cube with a closed 10 mm cubic cavity at its centre (z 5-15), one body: the outer box
    faces, and the cavity's six faces wound into the cavity (outward from the solid), tagged
    <body>/cavity/<name>. With ``holes`` the PLC names the cavity by one point inside it."""
    b = Builder()
    faces = []
    for name, loop in box_faces((0, 0, 0), (20, 20, 20)):
        b.facet(f"{body}/box/{name}", loop)
        faces.append((f"{body}/box/{name}", _area(loop), None))
    for name, loop in box_faces((5, 5, 5), (15, 15, 15)):
        b.facet(f"{body}/cavity/{name}", loop[::-1])
        faces.append((f"{body}/cavity/{name}", _area(loop), None))
    b.body(body, 8000.0 - 1000.0, (0, 0, 0), (20, 20, 20), faces, seed=(2.5, 2.5, 2.5))
    if holes:
        b.holes.append(dict(seed_mm=[10.0, 10.0, 10.0]))
    return b.solid()


def single_box(lo=(0, 0, 0), hi=(10, 10, 5), body="A"):
    """One box body."""
    b = Builder()
    add_box(b, body, lo, hi)
    return b.solid()


def parallelepiped(a=(10, 3, 1), b=(-2, 9, 4), c=(1, -3, 7), body="A"):
    """One body spanned by integer edge vectors a, b, c from the origin: six tilted planar faces whose
    corners are integers in mm, so each face is exactly coplanar as the worker writes it. Faces are
    named i0/i1 (across a), j0/j1 (across b), k0/k1 (across c)."""
    a, b, c = (np.array(v, dtype=float) for v in (a, b, c))
    corner = lambda i, j, k: tuple((i * a + j * b + k * c).tolist())
    volume = float(np.dot(a, np.cross(b, c)))
    quads = {"k0": [corner(0, 0, 0), corner(0, 1, 0), corner(1, 1, 0), corner(1, 0, 0)],
             "k1": [corner(0, 0, 1), corner(1, 0, 1), corner(1, 1, 1), corner(0, 1, 1)],
             "j0": [corner(0, 0, 0), corner(1, 0, 0), corner(1, 0, 1), corner(0, 0, 1)],
             "j1": [corner(0, 1, 0), corner(0, 1, 1), corner(1, 1, 1), corner(1, 1, 0)],
             "i0": [corner(0, 0, 0), corner(0, 0, 1), corner(0, 1, 1), corner(0, 1, 0)],
             "i1": [corner(1, 0, 0), corner(1, 1, 0), corner(1, 1, 1), corner(1, 0, 1)]}
    builder, faces = Builder(), []
    for name, loop in quads.items():
        builder.facet(f"{body}/p/{name}", loop)
        faces.append((f"{body}/p/{name}", _area(loop), None))
    points = np.array([corner(i, j, k) for i in (0, 1) for j in (0, 1) for k in (0, 1)])
    builder.body(body, volume, points.min(0), points.max(0), faces, seed=((a + b + c) / 2).tolist())
    return builder.solid()


def open_cup(t, size=20.0, body="A"):
    """An open-top box cup of planar walls: outer box [0, size]³ without its top, inner box
    [t, size - t]² x [t, size], the rim at z = size an annulus. Wall thickness ``t`` everywhere."""
    b, faces = Builder(), []
    outer = dict(box_faces((0, 0, 0), (size, size, size)))
    inner = dict(box_faces((t, t, t), (size - t, size - t, size)))
    for name in ("bottom", "front", "right", "back", "left"):
        b.facet(f"{body}/outer/{name}", outer[name])
        faces.append((f"{body}/outer/{name}", _area(outer[name]), None))
        b.facet(f"{body}/inner/{name}", inner[name][::-1])
        faces.append((f"{body}/inner/{name}", _area(inner[name]), None))
    b.facet(f"{body}/rim", outer["top"], holes=[inner["top"][::-1]])
    faces.append((f"{body}/rim", size * size - (size - 2 * t) ** 2, None))
    volume = size ** 3 - (size - 2 * t) ** 2 * (size - t)
    b.body(body, volume, (0, 0, 0), (size, size, size), faces, seed=(t / 2, t / 2, t / 2))
    return b.solid()


def slotted_block(gap, size=20.0, body="A"):
    """A 20 mm block with a straight slot of width ``gap`` cut halfway down through it (a U seen from
    the front): two thick prongs with a thin gap of air between them, no thin wall."""
    b, faces = Builder(), []
    x0, x1 = (size - gap) / 2, (size + gap) / 2
    h = size / 2                                    # the slot's floor
    P = lambda x, z: [(x, 0, z), (x, size, z)]
    # the outline in x-z (counter-clockwise seen from -y): extruded along y
    outline = [(0, 0), (size, 0), (size, size), (x1, size), (x1, h), (x0, h), (x0, size), (0, size)]
    front = [(x, 0, z) for x, z in outline]
    back = [(x, size, z) for x, z in outline][::-1]
    b.facet(f"{body}/front", front[::-1])
    b.facet(f"{body}/back", back[::-1])
    faces += [(f"{body}/front", 0.0, None), (f"{body}/back", 0.0, None)]
    for i in range(len(outline)):
        (xa, za), (xb, zb) = outline[i], outline[(i + 1) % len(outline)]
        quad = [(xa, 0, za), (xb, 0, zb), (xb, size, zb), (xa, size, za)]
        b.facet(f"{body}/side{i}", quad)
        faces.append((f"{body}/side{i}", 0.0, None))
    volume = size ** 3 - gap * (size - h) * size
    b.body(body, volume, (0, 0, 0), (size, size, size), faces, seed=(1.0, 1.0, 1.0))
    return b.solid()


def wedge_prism(angle_deg, length=20.0, depth=10.0, body="A"):
    """A prism whose cross-section is a triangle with ``angle_deg`` at the origin (one side along x of
    ``length``, the other at that angle, closed by a side normal to the first), extruded ``depth`` along z:
    an edge where two faces meet at that angle."""
    import math
    a = math.radians(angle_deg)
    tri2 = [(0.0, 0.0), (length, 0.0), (length, length * math.tan(a))]
    b, faces = Builder(), []
    bottom = [(x, y, 0.0) for x, y in tri2][::-1]
    top = [(x, y, depth) for x, y in tri2]
    b.facet(f"{body}/bottom", bottom); b.facet(f"{body}/top", top)
    faces += [(f"{body}/bottom", 0.0, None), (f"{body}/top", 0.0, None)]
    for i in range(3):
        (xa, ya), (xb, yb) = tri2[i], tri2[(i + 1) % 3]
        b.facet(f"{body}/side{i}", [(xa, ya, 0.0), (xb, yb, 0.0), (xb, yb, depth), (xa, ya, depth)])
        faces.append((f"{body}/side{i}", 0.0, None))
    volume = 0.5 * length * length * math.tan(a) * depth
    seed = (2 * length / 3, length * math.tan(a) / 3, depth / 2)
    b.body(body, volume, (0, 0, 0), (length, length * math.tan(a), depth), faces, seed=seed)
    return b.solid()
