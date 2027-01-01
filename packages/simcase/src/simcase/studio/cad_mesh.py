# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Mesh the bodies of a replayed CAD model from the worker's PLC (cad_document_v6.md section 8)."""
import base64
import hashlib
import json
import logging
import math
import os
import subprocess
import sys
import threading
import time
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal

import numpy as np

from simcase import TETRAHEDRA_PER_VOLUME, point_cap
from . import cad_near, cad_replay, mesh3d_jobs

ADAPTER_VERSION = 4
REL_TOL = 1e-6
#: cad_document_v16.md section 24: the most tetrahedra of a CAD mesh, and of a heat or electric run on it
HEAT_ELECTRIC_LIMIT = 900_000
#: section 24: the most tetrahedra of a run with a structure in it, counted before meshing and on its mesh, at either element
#: order (a maintainer decision of 2026-12-28; 600,000 before). Up to 744,000 every structure measured was solved, with at most
#: 7.9 GB and 710 s; near 880,000 one of six public parts took 925 s, over the 900 s limit of a run
STRUCTURE_LIMIT = 750_000
#: section 24: before meshing, a heat or electric run is refused only past this many times HEAT_ELECTRIC_LIMIT (the
#: estimate is a guess, and a part just over the limit is meshed to see)
BEFORE_MESHING_ALLOWANCE = 1.5
#: where the count before meshing stops: past it, it is not whole. The largest limit an estimate is compared with, so
#: that every run counts as far and the counts kept serve every run alike
COUNT_STOP = BEFORE_MESHING_ALLOWANCE * HEAT_ELECTRIC_LIMIT
_cache = OrderedDict()
#: the seconds each kept mesh took to make, by its key (cad_stage7d2.md section 5: a reused mesh's saved_s)
_seconds = {}
#: what the checks before meshing found, by _counts_key: ``no_gap`` (near_contact_gap found none), and ``estimate``
#: and ``volume`` (estimate_tetrahedra and volume_tetrahedra); a refusal is never here
_counts = OrderedDict()
COUNTS_KEPT = 64
_lock = threading.Lock()


def seconds_of(key):
    """The seconds the kept mesh of ``key`` took to make, or None."""
    with _lock:
        return _seconds.get(key)


def _interior_point(points, facet_triangles):
    """A point inside the closed boundary, found without names or axes: beside the largest
    boundary triangle, on the side where a ray crosses the boundary an odd number of times."""
    tris = np.concatenate(facet_triangles)
    a, b, c = tris[:, 0], tris[:, 1], tris[:, 2]
    normals = np.cross(b - a, c - a)
    areas = np.linalg.norm(normals, axis=1)
    k = int(areas.argmax())
    centre, normal = tris[k].mean(axis=0), normals[k] / areas[k]
    size = np.linalg.norm(points.max(axis=0) - points.min(axis=0))
    step = min(1e-4 * size, 0.1 * math.sqrt(areas[k] / 2))
    # A direction no face of an axis-aligned or regularly turned model lies along.
    ray = np.array([0.5772156649, 0.6180339887, 0.5338356420])
    ray /= np.linalg.norm(ray)

    def crossings(origin):
        # Moller-Trumbore against every triangle at once.
        e1, e2 = b - a, c - a
        p = np.cross(ray, e2)
        det = np.einsum("ij,ij->i", e1, p)
        ok = np.abs(det) > 1e-30
        inv = np.where(ok, 1 / np.where(ok, det, 1), 0)
        t = origin - a
        u = np.einsum("ij,ij->i", t, p) * inv
        q = np.cross(t, e1)
        v = (q @ ray) * inv
        w = np.einsum("ij,ij->i", e2, q) * inv
        return int(np.count_nonzero(ok & (u >= 0) & (v >= 0) & (u + v <= 1) & (w > 0)))

    inside = [x for x in (centre - normal * step, centre + normal * step) if crossings(x) % 2 == 1]
    if len(inside) != 1:
        raise ValueError("No interior point found for the CAD body.")
    return inside[0]


def _shown(tag):
    """A face's name as shown and saved: its reference, or None for a face without one.

    cad_document_v5.md section 10: such a face (a merged face or a piece of a split face) is meshed
    under the worker's internal tag `?<body>/<n>`, and a contact area under `~<a>|<b>`
    (cad_document_v6.md section 8); neither is a reference, shown as a face name or saved. The
    volume mesh keeps the tags: the solve needs every boundary face.
    """
    return None if tag.startswith(("?", "~")) else tag


def tag_bodies(tag):
    """The bodies a PLC tag belongs to: a face reference or `?<body>/<n>` one body, `~<a>|<b>` two."""
    if tag.startswith("~"):
        return tuple(tag[1:].split("|"))
    return (tag.lstrip("?").split("/", 1)[0],)


#: millimetres per document unit (the units of cad_document_v4.md section 3)
UNIT_MM = {"mm": 1.0, "cm": 10.0, "m": 1000.0, "in": 25.4}


class Plc:
    """A worker PLC in millimetres, version 1 (one body, one facet per tag) or 2 (several bodies,
    curved faces sampled and locked, contact areas; cad_document_v6.md section 8), with each facet
    triangulated once (by meshloom, as the mesher reads it)."""

    def __init__(self, solid):
        import meshloom

        plc = solid["plc"]
        self.version = plc.get("version", 1)
        self.points = np.asarray(plc["vertices_mm"], dtype=float)
        self.facets = plc["facets"]
        self.tags = list(plc["tags"])
        if len(self.tags) != len(self.facets) or not all(isinstance(t, str) and t for t in self.tags):
            raise ValueError("Each CAD facet needs a boundary name.")
        self.bodies = [b["id"] for b in solid["bodies"]]
        self.inward = {}  # what near_contact_gap leaves of _inward_surface for thin_wall_excess, by body
        self.flat_walls = {}  # the flat locked tags that are thin walls (thin_wall_excess), by body
        self.measures = {b["id"]: b["measure"] for b in solid["bodies"]}
        self.contacts = {c["tag"]: c for c in solid.get("contacts", [])}
        self.facet_pairs = plc.get("facet_pairs")  # cad_document_v16.md section 18.2.1, with --contact-pairs
        if self.version == 1:
            if len(set(self.tags)) != len(self.tags):
                raise ValueError("Each CAD facet needs a unique boundary name.")
            self.locked = []
            self.curved = {}
            self.curved_entries = []
            self.seeds = None
            self.holes = []
        else:
            self.locked = sorted(int(i) for i in plc["locked"])
            self.curved = {c["tag"]: float(c["deviation_mm"]) for c in plc.get("curved", [])}
            self.curved_entries = list(plc.get("curved", []))
            seeds = {r["body"]: np.asarray(r["seed_mm"], dtype=float) for r in plc["regions"]}
            if [r["body"] for r in plc["regions"]] != self.bodies:
                raise ValueError("The PLC regions do not follow the bodies of the reply.")
            self.seeds = seeds
        # PLC v2 holes (cad_document_v6.md section 8): one point inside each closed cavity, a space
        # outside every body; none when the field is absent
        self.holes = [np.asarray(h["seed_mm"], dtype=float) for h in plc.get("holes", [])]
        if any(p.shape != (3,) or not np.all(np.isfinite(p)) for p in self.holes):
            raise ValueError("A PLC hole point needs three finite coordinates.")
        locked = set(self.locked)
        self.triangles = [np.asarray(f[0], dtype=np.int64).reshape(1, 3) if i in locked and len(f) == 1 and len(f[0]) == 3
                          else np.asarray(meshloom.triangulate_facet(self.points, f).triangles, dtype=np.int64)
                          for i, f in enumerate(self.facets)]
        for tag in self.tags:
            for body in tag_bodies(tag):
                if body not in self.measures:
                    raise ValueError(f"The PLC tag {tag} names no body of the reply.")
        # the facets of each tag, and of each body with its tags in first-seen order: built once, so
        # that a body's or a tag's triangles are found without reading every facet again
        self.tag_facets, self.body_facets, self.body_tags = {}, {b: [] for b in self.bodies}, {b: {} for b in self.bodies}
        for i, tag in enumerate(self.tags):
            self.tag_facets.setdefault(tag, []).append(i)
            for body in tag_bodies(tag):
                self.body_facets[body].append(i)
                self.body_tags[body].setdefault(tag)

    def tag_triangles(self, tag):
        """The (k, 3, 3) corner coordinates in mm of the triangles of the facets tagged ``tag``."""
        rows = [self.triangles[i] for i in self.tag_facets.get(tag, [])]
        return self.points[np.concatenate(rows)] if rows else np.zeros((0, 3, 3))

    def tag_areas(self):
        """The area in mm² of each tag's facets."""
        p = self.points[np.concatenate(self.triangles)]                    # all at once: most facets are one triangle
        each = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
        out, start = {}, 0
        for tag, tri in zip(self.tags, self.triangles):
            out[tag] = out.get(tag, 0.0) + 0.5 * float(each[start] if len(tri) == 1 else each[start:start + len(tri)].sum())
            start += len(tri)
        return out

    def body_triangles(self, body):
        """The closed boundary of ``body``: its exposed facets and its contact facets, (k, 3, 3) in mm."""
        rows = [self.triangles[i] for i in self.body_facets[body]]
        return self.points[np.concatenate(rows)]


#: point-triangle pairs taken at once below: blocks that stay in the processor's cache
_PAIRS = 16_384


def _dot(a, b):
    """The scalar product of two vectors given by their three component arrays."""
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _blocks(x, tri):
    """The slices of ``x`` that make about ``_PAIRS`` pairs with ``tri``, each with its three component columns."""
    step = max(1, _PAIRS // max(1, len(tri)))
    for lo in range(0, len(x), step):
        yield slice(lo, lo + step), x[lo:lo + step].T[:, :, None]


def point_triangle_distance(x, tri):
    """The distance from each point of ``x`` (n, 3) to the nearest triangle of ``tri`` (m, 3, 3), by every triangle."""
    best = np.full(len(x), np.inf)
    step = max(1, 2_000_000 // max(1, len(tri)))
    for lo in range(0, len(x), step):
        best[lo:lo + step] = cad_near.distances(cad_near.columns(x[lo:lo + step][:, None, :]),
                                                *(cad_near.columns(tri[:, k]) for k in range(3))).min(axis=1)
    return best


class SizeField:
    """cad_document_v6.md section 8: size(x) = min(h, mesh_size(b), min over mesh_size faces f of
    (size_f + d(x, f) / 2)), in mm, d the distance to the face's facets in the PLC: the facets tagged
    with its reference and the contact facets of every contact whose faces include it."""

    def __init__(self, doc, plc, h_mm):
        scale = UNIT_MM[doc.get("unit", "mm")]
        self.h = float(h_mm)
        self.body_cap = {e["body"]: float(e["mesh_size"]) * scale
                         for e in doc.get("bodies", []) if "mesh_size" in e}
        self.faces = []
        for c in doc.get("conditions", []):
            if c.get("kind") != "mesh_size":
                continue
            for face in c["faces"]:
                tri = [plc.tag_triangles(face)]
                for tag, contact in plc.contacts.items():
                    if any(face in pair for pair in contact.get("faces", [])):
                        tri.append(plc.tag_triangles(tag))
                tri = np.concatenate(tri)
                if len(tri):
                    self.faces.append((float(c["size"]) * scale, tri))
        self._near = None
        self.smallest = min([self.h, *self.body_cap.values(), *(s for s, _ in self.faces)])

    def body_size(self, body):
        return min(self.h, self.body_cap.get(body, math.inf))

    def faces_at(self, x_mm):
        """min over mesh_size faces of (size_f + d / 2) at each point, inf without such faces."""
        if self._near is None:
            # faces of one size are one surface: size + d / 2 does not fall as d grows, so the least d gives the least term
            self._near = [(size, cad_near.Nearest(np.concatenate([tri for s, tri in self.faces if s == size]),
                                             cad_replay.stop_if_over))
                          for size in dict.fromkeys(s for s, _ in self.faces)]
        out = np.full(len(x_mm), np.inf)
        for size, nearest in self._near:
            out = np.minimum(out, size + nearest(x_mm) / 2)
        return out

    def at(self, x_mm, body):
        """size(x) of section 8 at points of one body: min(h, the body's mesh_size, the faces' terms)."""
        return np.minimum(self.body_size(body), self.faces_at(np.asarray(x_mm, dtype=float)))

    def field_mm(self):
        """meshloom's ``h_field`` in millimetres, or None without mesh_size faces."""
        if not self.faces:
            return None
        return lambda x_mm: np.maximum(self.faces_at(np.asarray(x_mm, dtype=float)), 1e-9)


def winding_inside(x, tri):
    """Whether each point of ``x`` (n, 3) lies inside the closed triangle surface ``tri`` (m, 3, 3):
    its generalized winding number (the solid angles of the triangles, Van Oosterom and Strackee)
    exceeds one half. Robust on rays through edges and vertices, unlike a parity count."""
    w = np.zeros(len(x))
    corners = [tri[:, k].T.copy() for k in range(3)]
    for part, p in _blocks(x, tri):
        a, b, c = ([corner[k] - p[k] for k in range(3)] for corner in corners)
        la, lb, lc = (np.sqrt(_dot(v, v)) for v in (a, b, c))
        num = _dot(a, (b[1] * c[2] - b[2] * c[1], b[2] * c[0] - b[0] * c[2], b[0] * c[1] - b[1] * c[0]))
        den = la * lb * lc + _dot(a, b) * lc + _dot(b, c) * la + _dot(c, a) * lb
        w[part] = np.arctan2(num, den).sum(axis=1) / (2 * math.pi)
    return np.abs(w) > 0.5


#: cad_document_v8.md section 7: a wall thinner than about the size is meshed with cells about this
#: many times its thickness (meshloom refines a facet the opposite wall encroaches). Measured on an
#: open box cup of planar walls, outer 20 mm, at sizes 1 and 2 mm and thicknesses 0.25 to 1 mm: the
#: count gives an equivalent size of 1.23 to 1.26 times the thickness.
THIN_SIZE = 1.26
#: the least thickness the estimate reads, a fraction of the size (keeps a sharp wedge finite)
THIN_FLOOR = 0.05
#: tetrahedra per locked triangle of a thin wall: the worker samples the planar faces of a wall thinner
#: than the size / THIN_SIZE into locked triangles (cad_document_v9.md section 7), the mesher adds no
#: point to them and fills the wall across its thickness. Measured on the box of case S1 shelled to
#: t = 0.1-1.2 mm at h = 1 and 2 mm: 1.6-3.1 tetrahedra per locked triangle.
LOCKED_THIN_TETRAHEDRA = 3.2
#: the same on a flat face: a flat sheet one prism thick has 3 tetrahedra for its 2 surface triangles, 1.5 for each,
#: of which LOCKED_TETRAHEDRA is counted with every locked triangle
FLAT_LOCKED_THIN_TETRAHEDRA = 0.879
#: and tetrahedra for each length of a wall's thickness along an edge at which two such walls meet at an angle: 0.2 to 2.4 on
#: angles, tubes, open boxes and ribs of 0.1 to 1 mm. Without it an open box of 0.1 mm at 2 mm is counted 1.6 times too low
THIN_CREASE_TETRAHEDRA = 1.0
#: a flat locked face that is a thin wall over at least this share of its area is not graded: one prism fills the wall behind
#: its triangles, which are counted here, and there is no volume for the mesher to grade them into
WALL_SHARE = 0.5


def _surface_samples(tri, spacing):
    """Points on each triangle of ``tri`` (m, 3, 3) about ``spacing`` apart, as many as its area needs:
    rows along its longest side and across its height (a long thin triangle gets points along its
    length, not a square grid on its longest side). A point at fraction u of a cross-section at height
    fraction v toward the apex; the density grows as 1 / (1 - v), so each weight carries (1 - v) and a
    triangle's weights sum to its area. Returns (points, weights, triangle of each point)."""
    a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]
    corners = np.stack([a, b, c], axis=1)
    lengths = np.linalg.norm(np.stack([b - a, c - b, a - c], axis=1), axis=2)
    k = np.argmax(lengths, axis=1)
    rows = np.arange(len(tri))
    base0, base1, apex = corners[rows, k], corners[rows, (k + 1) % 3], corners[rows, (k + 2) % 3]
    area = 0.5 * np.linalg.norm(np.cross(base1 - base0, apex - base0), axis=1)
    longest = lengths[rows, k]
    height = 2 * area / np.maximum(longest, 1e-300)
    along = np.maximum(1, np.ceil(longest / spacing)).astype(np.int64)
    across = np.maximum(1, np.ceil(height / spacing)).astype(np.int64)
    count = along * across
    idx = np.repeat(rows, count)
    local = np.arange(int(count.sum())) - np.repeat(np.cumsum(count) - count, count)
    u = (local % along[idx] + 0.5) / along[idx]
    v = (local // along[idx] + 0.5) / across[idx]
    points = base0[idx] + (u * (1 - v))[:, None] * (base1 - base0)[idx] + v[:, None] * (apex - base0)[idx]
    weights = area[idx] * 2 * (1 - v) / (along[idx] * across[idx])
    return points, weights, idx


def _inward_surface(plc, body):
    """(triangles (m, 3, 3), unit inward normals (m, 3), the tags, the tag of each triangle (m,)) of
    ``body``'s boundary. The triangles of one facet tag share an orientation, so one winding test per
    tag (on its largest triangle) gives the inward side of all of them."""
    whole = plc.body_triangles(body)
    scale = float(np.ptp(whole.reshape(-1, 3), axis=0).max())
    tris, inward, names, owner, probes = [], [], [], [], []
    for tag in plc.body_tags[body]:
        t3 = plc.tag_triangles(tag)
        n = np.cross(t3[:, 1] - t3[:, 0], t3[:, 2] - t3[:, 0])
        norm = np.linalg.norm(n, axis=1)
        keep = norm > 0
        if not keep.any():
            continue
        t3, n, norm = t3[keep], n[keep] / norm[keep, None], norm[keep]
        k = int(np.argmax(norm))
        probes.append(t3[k].mean(axis=0) - 1e-6 * scale * n[k])
        tris.append(t3)
        inward.append(n)
        owner.append(np.full(len(t3), len(names)))
        names.append(tag)
    if not tris:
        return np.zeros((0, 3, 3)), np.zeros((0, 3)), [], np.zeros(0, dtype=np.int64)
    signs = np.where(_inside(plc, body)(np.array(probes)), -1.0, 1.0)      # one search serves every tag
    return np.concatenate(tris), np.concatenate([s * n for s, n in zip(signs, inward)]), names, np.concatenate(owner)


def _thin_creases(faces):
    """The length over the thickness, summed over the edges at which two of the flat thin faces of ``faces`` (tuples of
    triangles, inward normal, thickness) meet at more than about 8 degrees; the thickness is the two walls' mean."""
    if len(faces) < 2:
        return 0.0
    ends = np.concatenate([tri[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2, 3) for tri, _, _ in faces])
    face = np.repeat(np.arange(len(faces)), [3 * len(tri) for tri, _, _ in faces])
    nodes = np.unique(ends.reshape(-1, 3), axis=0, return_inverse=True)[1].reshape(-1, 2)
    order = np.lexsort((np.sort(nodes, axis=1)[:, 1], np.sort(nodes, axis=1)[:, 0]))
    edge, face, ends = np.sort(nodes, axis=1)[order], face[order], ends[order]
    met = np.flatnonzero((edge[1:] == edge[:-1]).all(axis=1) & (face[1:] != face[:-1]))
    normal, thickness = np.array([n for _, n, _ in faces]), np.array([t for _, _, t in faces])
    met = met[np.einsum("ij,ij->i", normal[face[met]], normal[face[met + 1]]) < 0.99]
    length = np.linalg.norm(ends[met, 1] - ends[met, 0], axis=1)
    return float(np.sum(length / ((thickness[face[met]] + thickness[face[met + 1]]) / 2)))


def thin_wall_excess(plc, body, size):
    """The integral of (1 / (THIN_SIZE t)³ - 1 / size³) over the walls of ``body`` thinner than
    size / THIN_SIZE, t the local thickness (cad_document_v8.md section 7). The boundary is sampled
    about size / 2 apart; the thickness at a sample is the distance along its inward normal to the
    nearest sample within size / THIN_SIZE that faces it and lies ahead; each sample stands for half
    the wall's volume over its area. Facing means normals within about 26 degrees of opposite (a
    wall's two sides are nearly parallel): the two faces of a wedge, such as a cone meeting a plane at
    45 degrees, approach each other only at their edge, where the mesher grades its cells, and are no
    wall. A thickness is read as at least THIN_FLOOR times the size, so that a sharp wedge's thickness
    going to 0 at its edge keeps the integral finite. A gap outside the body (a slot) is not a wall:
    its sides' inward normals point apart.

    A wall whose facets are locked (the worker samples the planar faces of a thin wall into locked
    triangles, cad_document_v9.md section 7) is not refined: its samples add nothing to the integral,
    and each locked triangle of a tag with thin samples counts LOCKED_THIN_TETRAHEDRA tetrahedra
    instead, FLAT_LOCKED_THIN_TETRAHEDRA where the tag is flat; the edges at which such flat walls meet add
    THIN_CREASE_TETRAHEDRA for each thickness of their length (cad_document_v16.md section 21.3). All are divided by
    TETRAHEDRA_PER_VOLUME, the caller's factor. Returns (excess, thin samples). The flat tags thin over at least
    WALL_SHARE of their area are kept in ``plc.flat_walls`` for ``count_tetrahedra``, which leaves them out of the grading."""
    # the gap check of the same PLC has built it; taken, so that it is not held while the run solves
    tri, inward, names, owner_tag = plc.inward.pop(body, None) or _inward_surface(plc, body)
    plc.flat_walls[body] = []
    if not len(tri):
        return 0.0, 0
    points, weights, owner = _surface_samples(tri, size / 2)
    n = inward[owner]
    reach = size / THIN_SIZE
    thickness = cad_near.thickness(points, n, reach, 1e-9 * size)
    thin = thickness < reach
    locked_facets = set(plc.locked)
    locked_tag = np.array([all(i in locked_facets for i in plc.tag_facets[name]) for name in names])
    sample_tag = owner_tag[owner]
    free = thin & ~locked_tag[sample_tag]
    t = np.maximum(thickness[free], THIN_FLOOR * size)
    excess = float(np.sum(weights[free] * t / 2 * (1 / (THIN_SIZE * t) ** 3 - 1 / size ** 3)))
    locked_thin = {int(k) for k in np.unique(sample_tag[thin]) if locked_tag[k]}
    count, walls = 0.0, []
    for k in sorted(locked_thin):
        own = owner_tag == k
        facing = inward[own]
        flat = np.abs(facing @ facing[0]).min() > 1 - 1e-6
        count += (FLAT_LOCKED_THIN_TETRAHEDRA if flat else LOCKED_THIN_TETRAHEDRA) * len(facing)
        if flat:
            across = float(np.median(thickness[thin & (sample_tag == k)]))
            walls.append((tri[own], facing[0], max(across, THIN_FLOOR * size)))
            if float(weights[thin & (sample_tag == k)].sum()) >= WALL_SHARE * float(weights[sample_tag == k].sum()):
                plc.flat_walls[body].append(names[k])
    count += THIN_CREASE_TETRAHEDRA * _thin_creases(walls)
    excess += count / TETRAHEDRA_PER_VOLUME
    return excess, int(thin.sum())


#: stage 8 (prototype): two bodies whose facing faces are closer than this fraction of the smaller body size,
#: with no contact between them, are refused (``gap``). Measured on a cube in an air box 0.1 mm larger on
#: each side at h 2 mm: the gap is meshed as an empty cavity (368,119 tetrahedra in 113 s at 0.1 mm,
#: 92,275 in 26 s at 0.2 mm, the point cap at 0.05 mm), and heat does not cross it.
GAP_FRACTION = 0.1
#: the most surface samples near_contact_gap takes for one pair of bodies (both sides together); about
#: 50 bytes each in the neighbour query.
GAP_SAMPLES = 200_000



def _triangle_areas(tri):
    return 0.5 * np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1)


def near_contact_gap(plc, sizes):
    """The first pair of bodies whose outer faces face each other (outward normals within about 26 degrees
    of opposite) less than GAP_FRACTION times the smaller body size apart without touching, as ``(bodies,
    gap_mm, limit_mm, area_mm2, faces)``, or None. Each body's boundary outside its contacts is sampled
    about the limit apart, or wider when that would take more than GAP_SAMPLES points for the pair (a small
    size: h 0.01 mm on a 20 mm part); a sample of one body pairs with a sample of the other that lies ahead
    along its outward normal by more than 1e-9 of the size and at most the limit (exact at any spacing),
    within the spacing across. ``area_mm2`` sums the weights of the first body's samples that pair."""
    from scipy.spatial import cKDTree

    bodies = list(plc.bodies)
    if len(bodies) < 2:
        return None
    surf = {}
    for b in bodies:
        tri, inward, names, owner = plc.inward[b] = _inward_surface(plc, b)
        keep = np.array([not names[k].startswith("~") for k in owner], dtype=bool) if len(owner) else np.zeros(0, bool)
        surf[b] = (tri[keep], -inward[keep], [names[k] for k in owner[keep]])
    for i, a in enumerate(bodies):
        for b in bodies[i + 1:]:
            limit = GAP_FRACTION * min(sizes.body_size(a), sizes.body_size(b))
            ta, na, ga = surf[a]
            tb, nb, gb = surf[b]
            if not len(ta) or not len(tb):
                continue
            lo_b, hi_b = tb.reshape(-1, 3).min(0) - limit, tb.reshape(-1, 3).max(0) + limit
            near_a = np.all((ta.max(1) >= lo_b) & (ta.min(1) <= hi_b), axis=1)
            lo_a, hi_a = ta.reshape(-1, 3).min(0) - limit, ta.reshape(-1, 3).max(0) + limit
            near_b = np.all((tb.max(1) >= lo_a) & (tb.min(1) <= hi_a), axis=1)
            if not near_a.any() or not near_b.any():
                continue
            ia, ib = np.flatnonzero(near_a), np.flatnonzero(near_b)
            spacing = max(limit, math.sqrt((_triangle_areas(ta[ia]).sum() + _triangle_areas(tb[ib]).sum())
                                           / GAP_SAMPLES))
            pa, wa, oa = _surface_samples(ta[ia], spacing)
            pb, _, ob = _surface_samples(tb[ib], spacing)
            oa, ob = ia[oa], ib[ob]
            hits = cKDTree(pb).query_ball_point(pa, limit + spacing)
            best, area, faces = math.inf, 0.0, None
            tiny = 1e-9 * sizes.h
            for k, js in enumerate(hits):
                if not js:
                    continue
                js = np.asarray(js)
                n = na[oa[k]]
                facing = nb[ob[js]] @ n < -0.9
                d = pb[js] - pa[k]
                ahead = d @ n
                across = np.linalg.norm(d - ahead[:, None] * n, axis=1)
                ok = facing & (ahead > tiny) & (ahead <= limit) & (across <= spacing)
                if ok.any():
                    area += wa[k]
                    m = int(np.argmin(np.where(ok, ahead, np.inf)))
                    if ahead[m] < best:
                        best, faces = float(ahead[m]), [ga[oa[k]], gb[ob[js[m]]]]
            if faces is not None:
                return [a, b], best, limit, float(area), faces
    return None


def _plc_of(prepared):
    """The ``Plc`` of ``prepared``'s solid, built once for the checks before meshing."""
    solid, plc = prepared.get("read", (None, None))
    if solid is not prepared["solid"]:
        plc = Plc(prepared["solid"])
        prepared["read"] = prepared["solid"], plc
    return plc


def _counts_key(prepared):
    """The key of what the checks before meshing count: the mesh key's identity, and what else the checks read
    beside it, the bodies with their measures, the contacts and this module's own numbers. No limit is in it."""
    solid = prepared["solid"]
    reads = dict(mesh=_identity(prepared)[0], bodies=[[b["id"], b["measure"]] for b in solid["bodies"]],
                 contacts=solid.get("contacts", []),
                 numbers=[GAP_FRACTION, GAP_SAMPLES, THIN_SIZE, THIN_FLOOR, LOCKED_THIN_TETRAHEDRA,
                          FLAT_LOCKED_THIN_TETRAHEDRA, THIN_CREASE_TETRAHEDRA, WALL_SHARE, SURFACE_GRADING_TETRAHEDRA, FACE_GRADING_TETRAHEDRA,
                          TETRAHEDRA_PER_VOLUME, TETRAHEDRA_PER_BODY_VOLUME, TETRAHEDRA_PER_SURFACE, LOCKED_TETRAHEDRA])
    return hashlib.sha256(json.dumps(reads, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def _counted(key):
    """What is kept under ``key``, empty when nothing is."""
    with _lock:
        if key in _counts:
            _counts.move_to_end(key)
        return dict(_counts.get(key, {}))


def _keep_counts(key, **found):
    with _lock:
        _counts[key] = dict(_counts.get(key, {}), **found)
        _counts.move_to_end(key)
        while len(_counts) > COUNTS_KEPT:
            _counts.popitem(last=False)


def gap_refusal(prepared):
    """CAD_MESH_UNSUPPORTED ``gap`` (stage 8 prototype): see near_contact_gap. That a model has no such gap is
    kept (_counts); a gap is looked for again each time."""
    key = _counts_key(prepared)
    if _counted(key).get("no_gap"):
        return None
    plc = _plc_of(prepared)
    if len(plc.bodies) < 2:
        return None
    found = near_contact_gap(plc, SizeField(prepared["doc"], plc, prepared["settings"]["h_mm"]))
    if found is None:
        _keep_counts(key, no_gap=True)
        return None
    pair, gap, limit, area, faces = found
    return _refused("CAD_MESH_UNSUPPORTED", f"Bodies {pair[0]} and {pair[1]} face each other {gap:.3g} mm apart without "
                    "touching, closer than the mesh can resolve: close the gap so that the bodies touch, or set a mesh "
                    "size that fits the gap.",
                    reason="gap", bodies=pair, gap_mm=gap, limit_mm=limit, area_mm2=area, faces=faces)


#: The count before meshing, n = 4.734 V/s³ + 2.415 A/s² + thin walls + 14.859 G + 0.621 B over the bodies: V a body's
#: volume, s its size, A the area of the facets the mesher may cut itself, G the surface grading and B the locked
#: triangles. The four numbers are a least squares fit of ln(mesh / n) over 192 meshes of the CAD tests, on which mesh / n
#: is 0.58 to 1.60. A flat face has more tetrahedra beside it than the volume it bounds alone gives, which a count by volume
#: leaves out: a plate as thick as the size has 1.7 times 6.3 V/s³.
TETRAHEDRA_PER_BODY_VOLUME = 4.734
TETRAHEDRA_PER_SURFACE = 2.415
LOCKED_TETRAHEDRA = 0.621
#: cad_stage7c.md section 3.1: tetrahedra per unit of the surface grading G (surface_grading). A face
#: sampled finer than the size (a curved face at the curve tolerance) keeps its boundary triangles, and
#: the mesher grades the volume from them up to the size.
SURFACE_GRADING_TETRAHEDRA = 14.859
#: what a mesh_size face's own excess is compared with, per unit of G: only what it has above this is added to the grading,
#: since the grading counts the fine triangles of such a face too
FACE_GRADING_TETRAHEDRA = 20.0


def surface_grading(plc, body, size, without=()):
    """cad_stage7c.md section 3.1: G = sum over the boundary triangles of ``body`` of
    A (1 / s² - 1 / size²) / 2, s the triangle's longest edge capped at ``size`` (mm, so G is a count
    of triangles: the excess of the replayed surface over one triangulated at the size). ``without``: tags left out, the flat
    faces of thin walls, whose triangles the thin walls' term counts (section 21.3)."""
    tri = (np.concatenate([np.zeros((0, 3, 3))] + [plc.tag_triangles(t) for t in plc.body_tags[body] if t not in without])
           if without else plc.body_triangles(body))
    if not len(tri):
        return 0.0
    longest = np.max(np.stack([np.linalg.norm(tri[:, i] - tri[:, j], axis=1)
                               for i, j in ((0, 1), (1, 2), (2, 0))], axis=1), axis=1)
    area = 0.5 * np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1)
    s = np.minimum(longest, size)
    return float(np.sum(area * (1 / s ** 2 - 1 / size ** 2)) / 2)


def surface_tetrahedra(plc, body, size):
    """The surface term of ``estimate_tetrahedra`` for ``body``: TETRAHEDRA_PER_SURFACE A / size² with A the area of the
    facets that are not locked, and LOCKED_TETRAHEDRA for each locked triangle."""
    locked, area, count = set(plc.locked), 0.0, 0
    for i in plc.body_facets[body]:
        if i in locked:
            count += len(plc.triangles[i])
        else:
            q = plc.points[plc.triangles[i]]
            area += 0.5 * float(np.linalg.norm(np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]), axis=1).sum())
    return TETRAHEDRA_PER_SURFACE * area / size ** 2 + LOCKED_TETRAHEDRA * count


def volume_tetrahedra(plc, sizes):
    """The volume term of ``estimate_tetrahedra``: TETRAHEDRA_PER_BODY_VOLUME sum(V_b / s_b³) with each body's exact
    volume and size s_b = min(h, mesh_size(b)), the tetrahedra the target sizes alone would make. Beside the full
    estimate it tells whether thin walls, graded surfaces and local sizes, rather than the target size, set the
    count (cad_document_v16.md section 15.6)."""
    return sum(TETRAHEDRA_PER_BODY_VOLUME * plc.measures[b]["volume"] / sizes.body_size(b) ** 3 for b in plc.bodies)


def estimate_tetrahedra(plc, sizes, limit=STRUCTURE_LIMIT, parts=None):
    """The tetrahedra expected of a mesh (cad_document_v6.md section 8), the sum over the bodies, each with its exact volume
    V_b and size s_b = min(h, mesh_size(b)), of

    - the volume term TETRAHEDRA_PER_BODY_VOLUME V_b / s_b³ (volume_tetrahedra);
    - the surface term (surface_tetrahedra);
    - the walls thinner than about the size (cad_document_v8.md section 7, TETRAHEDRA_PER_VOLUME thin_wall_excess);
    - the surface grading SURFACE_GRADING_TETRAHEDRA G_b (cad_stage7c.md section 3.1, surface_grading), without the flat faces
      of thin walls;
    - near mesh_size faces, what TETRAHEDRA_PER_VOLUME E_b has above FACE_GRADING_TETRAHEDRA G_b, since the grading
      counts the fine triangles of such a face too.

    E_b is the integral of (1 / size³ - 1 / s_b³). A mesh_size face only lowers the size within 2 (s_b - size_f) of it, so it
    is integrated on an octree over that zone, each cell refined until its edge is no longer than the smallest size the
    field can take in it (the field changes by at most half the distance), and counted for the body that holds its centre.
    No term is negative, so the count stops as soon as the total passes ``limit``. ``parts``, a dict, is given what
    ``count_tetrahedra`` found."""
    found = count_tetrahedra(plc, sizes, limit)
    if parts is not None:
        parts.update(found)
    return found["estimate"]


def _flat_locked(plc, body):
    """The tags of ``body`` whose facets are locked triangles in one plane: the faces of thin walls, however thin."""
    locked, out = set(plc.locked), []
    for tag in plc.body_tags[body]:
        if all(i in locked for i in plc.tag_facets[tag]):
            t3 = plc.tag_triangles(tag)
            n = np.cross(t3[:, 1] - t3[:, 0], t3[:, 2] - t3[:, 0])
            length = np.linalg.norm(n, axis=1)
            n = n[length > 0] / length[length > 0, None]
            if len(n) and np.abs(n @ n[0]).min() > 1 - 1e-6:
                out.append(tag)
    return out


def count_tetrahedra(plc, sizes, limit=STRUCTURE_LIMIT):
    """``estimate_tetrahedra`` with its parts: ``{estimate, volume, fixed, graded, graded_share, whole}``. ``volume``
    is the volume term, ``graded`` the surface grading of the bodies (K G_b summed), counted in full even where the
    count stops (it is one pass over the triangles), and ``fixed`` the rest: the volume and surface terms, the thin walls
    and the mesh_size faces' excess. ``graded_share`` is ``graded`` over the count with it (the curved surfaces' share,
    cad_document_v16.md section 21). ``whole`` is False when the count stopped part way past ``limit``: ``estimate``
    is then a lower bound, and ``fixed`` is not given (None). The flat faces of thin walls are
    not graded; where the count stops before it has looked for thin walls, no flat locked face is."""
    volume = volume_tetrahedra(plc, sizes)

    def gradings(without):
        found = {b: surface_grading(plc, b, sizes.body_size(b), without(b)) for b in plc.bodies}
        return found, SURFACE_GRADING_TETRAHEDRA * sum(found.values())

    def stopped(counted, graded):
        # the grading is not in a count that stopped before it was added
        return dict(volume=volume, fixed=None, graded=graded, whole=False, estimate=counted,
                    graded_share=graded / (counted + graded) if counted + graded > 0 else 0.0)

    base = volume
    # cad_document_v8.md section 7: a wall thinner than about the size has cells of about its thickness
    base += sum(surface_tetrahedra(plc, b, sizes.body_size(b)) for b in plc.bodies)
    if base > limit:
        return stopped(base, gradings(lambda b: _flat_locked(plc, b))[1])
    base += sum(TETRAHEDRA_PER_VOLUME * thin_wall_excess(plc, b, sizes.body_size(b))[0] for b in plc.bodies)
    grading, graded = gradings(lambda b: plc.flat_walls[b])
    if base > limit:
        return stopped(base, graded)
    if not sizes.faces:
        total = base + graded
        return dict(volume=volume, estimate=total, fixed=base, graded=graded, whole=True,
                    graded_share=graded / total if total > 0 else 0.0)
    excess = _face_excess(plc, sizes, lambda e: base + graded + sum(_face_tetrahedra(e, grading).values()), limit)
    above = sum(_face_tetrahedra(excess, grading).values())
    total = base + graded + above
    share = graded / total if total > 0 else 0.0
    if total > limit:                                    # _face_excess may have stopped part way
        return dict(volume=volume, fixed=None, graded=graded, whole=False, estimate=total, graded_share=share)
    return dict(volume=volume, estimate=total, fixed=base + above, graded=graded, whole=True, graded_share=share)


def _face_tetrahedra(excess, grading):
    """What the mesh_size faces add to each body beside its surface grading (``estimate_tetrahedra``), from the excess
    integrals E_b and the gradings G_b."""
    return {b: max(0.0, TETRAHEDRA_PER_VOLUME * excess[b] - FACE_GRADING_TETRAHEDRA * grading[b]) for b in grading}


def body_shares(plc, sizes):
    """Each body's part of ``estimate_tetrahedra``'s count, all its terms, integrated in full (no stop at a limit). They
    add up to the estimate whenever the estimate stays under its limit. A study listing its bodies counts the listed
    bodies' share for its elastic solve (cad_document_v16.md section 18.5)."""
    thin = {b: thin_wall_excess(plc, b, sizes.body_size(b))[0] for b in plc.bodies}
    grading = {b: surface_grading(plc, b, sizes.body_size(b), plc.flat_walls[b]) for b in plc.bodies}
    faces = _face_tetrahedra(_face_excess(plc, sizes, lambda e: 0.0, math.inf) if sizes.faces
                             else dict.fromkeys(plc.bodies, 0.0), grading)
    return {b: TETRAHEDRA_PER_BODY_VOLUME * plc.measures[b]["volume"] / sizes.body_size(b) ** 3
            + surface_tetrahedra(plc, b, sizes.body_size(b))
            + TETRAHEDRA_PER_VOLUME * thin[b]
            + SURFACE_GRADING_TETRAHEDRA * grading[b] + faces[b] for b in plc.bodies}


def _inside(plc, body):
    """``winding_inside`` for the boundary of ``body``, by the triangles a ray meets."""
    rows, surface = np.concatenate([plc.triangles[i] for i in plc.body_facets[body]]), plc.body_triangles(body)
    return cad_near.Inside(plc.points, np.asarray(rows, dtype=np.int64), lambda x: winding_inside(x, surface))


#: the most cubes of ``_face_excess``'s octree taken together, and how many such blocks side by side, on up to as many threads
CUBES_AT_ONCE = 4096
BLOCKS_AT_ONCE = 4
#: how many cubes it takes in all before it stops for a count past its limit: a count that ends sooner is told in full
CUBES_PAST_LIMIT = 400_000


def _face_excess(plc, sizes, total, limit):
    """Each body's excess integral of (1 / size³ - 1 / s_b³) near the mesh_size faces (``estimate_tetrahedra``), on an
    octree summed level by level; the levels end once ``total(excess)`` passes ``limit``.

    The cubes are halved a block at a time, the first block down to its leaves before the next, so that few are held. A
    cube that no body's surface touches lies whole inside or outside each body, and one outside them all is left out with
    everything in it. Past the limit and CUBES_PAST_LIMIT cubes the rest is not measured: the excess is then what the
    blocks so far give, a lower bound."""
    largest = max(sizes.body_size(b) for b in plc.bodies)
    lo = np.min([plc.measures[b]["bbox"]["min"] for b in plc.bodies], axis=0) - 1e-9
    hi = np.max([plc.measures[b]["bbox"]["max"] for b in plc.bodies], axis=0) + 1e-9
    edge = widest = float((hi - lo).max())
    inside_of = {b: _inside(plc, b) for b in plc.bodies}
    closed = all(inside.closed for inside in inside_of.values())        # else no cube is known to lie on one side
    # each triangle once with each size: several conditions may name one face, and several faces have one reference
    sized = np.unique(np.concatenate([np.column_stack([tri.reshape(-1, 9), np.full(len(tri), size)]) for size, tri in sizes.faces]), axis=0)
    field_of = cad_near.Field(sized[:, :9].reshape(-1, 3, 3), sized[:, 9])
    facets = list(dict.fromkeys(i for b in plc.bodies for i in plc.body_facets[b]))
    surface = plc.points[np.concatenate([plc.triangles[i] for i in facets])]
    # the triangles of each body's boundary among them
    bounds = [np.repeat(np.isin(facets, plc.body_facets[b]), [len(plc.triangles[i]) for i in facets]) for b in plc.bodies]
    low, high = surface.min(axis=1), surface.max(axis=1)
    slack = 1e-9 * (float(np.abs(surface).max()) + edge)
    corners = np.array([[i, j, k] for i in (-1, 1) for j in (-1, 1) for k in (-1, 1)])
    levels, running, cubes = [], dict.fromkeys(plc.bodies, 0.0), 0

    def every(count):
        return cad_near.Lists(np.array([count]), np.arange(count))

    def turns_at(centres, start, turns, walls):
        """How often each body's boundary goes round each of ``centres``: as often as round ``start``, the centre of the
        cube it is a part of, but for the triangles of that cube's ``walls`` on the way."""
        owner = walls.owner()
        p, q, t = start[owner], centres[owner], walls.triangle
        on = np.flatnonzero(((np.minimum(p, q) <= high[t] + slack) & (np.maximum(p, q) >= low[t] - slack)).all(axis=1))
        owner, t = owner[on], t[on]
        way = cad_near.passed(p[on], q[on], [surface[t, k] for k in range(3)], slack)
        out = np.empty_like(turns)
        for k, b in enumerate(plc.bodies):
            of = bounds[k][t]
            out[:, k] = turns[:, k] - np.bincount(owner[of], way[of], len(centres))
            unknown = np.isnan(out[:, k])
            if unknown.any():
                out[unknown, k] = inside_of[b].turns(centres[unknown])
        return out

    # (level, edge, centres, the faces' triangles, then of the cube each is a part of: the surface's triangles in it, its
    # centre and how often each body's boundary goes round that, nan where not known)
    centre = (lo + edge / 2)[None, :]
    todo = [(0, edge, centre, every(len(field_of.size)), every(len(surface)), centre, np.full((1, len(plc.bodies)), np.nan))]

    def summed():
        """The excess of the terms so far, level by level as long as the limit is not passed."""
        excess = dict.fromkeys(plc.bodies, 0.0)
        for edge, terms in levels:
            for b, parts in terms.items():
                if parts:
                    excess[b] += float(edge ** 3 * np.concatenate(parts).sum())
            if total(excess) > limit:
                break
        return excess

    def taken(block):
        """What a block's leaves add, (level, edge, per body a term for each), and the blocks of its other cubes' parts."""
        level, edge, centres, faces, walls, start, turns = block
        half_diag = edge * math.sqrt(3) / 2
        if closed:
            turns = turns_at(centres, start, turns, walls)
            owner = walls.owner()
            at = centres[owner]
            walls = walls.where((np.maximum(low[walls.triangle] - at, at - high[walls.triangle]) <= edge / 2 + slack).all(axis=1))
            # a cube of the smallest size is a leaf, which counts by its centre
            left = np.flatnonzero((turns != 0).any(axis=1) | ((walls.count > 0) & (edge > sizes.smallest)))
            centres, faces, walls, turns = centres[left], faces.of(left), walls.of(left), turns[left]
        field, value = field_of.at(centres, faces)
        near = field - half_diag / 2 < largest
        done = near & (edge <= np.maximum(field - half_diag / 2, sizes.smallest))
        terms, parted = {}, []
        if done.any():
            # the 2 x 2 x 2 Gauss points of each leaf, which integrate the convex 1 / size³ closely
            gauss = corners * (edge / (2 * math.sqrt(3)))
            leaves = np.flatnonzero(done)
            within = np.abs(turns[leaves]) > 0.5
            for k, b in enumerate(plc.bodies):
                unknown = np.isnan(turns[leaves, k])
                within[unknown, k] = inside_of[b](centres[leaves[unknown]])
            used = within.any(axis=1)                       # only a leaf inside a body counts
            leaves, within = leaves[used], within[used]
            close = field_of.within(faces, field, value, edge / 2, largest).of(np.repeat(leaves, 8))
            s_face = field_of.at((centres[leaves][:, None, :] + gauss[None]).reshape(-1, 3), close)[0].reshape(len(leaves), 8)
            for k, b in enumerate(plc.bodies):
                s_b = sizes.body_size(b)
                active = (s_face.min(axis=1) < s_b) & within[:, k]
                if active.any():
                    terms[b] = (1 / np.minimum(s_face[active], s_b) ** 3 - 1 / s_b ** 3).mean(axis=1)
        halved = np.repeat(np.flatnonzero(near & ~done), 8)
        if len(halved):
            faces = field_of.within(faces, field, value, half_diag, largest)
            parts = centres[halved] + np.tile(corners * (edge / 4), (len(halved) // 8, 1))
            for at in range(0, len(halved), CUBES_AT_ONCE):
                some = halved[at:at + CUBES_AT_ONCE]
                parted.append((level + 1, edge / 2, parts[at:at + CUBES_AT_ONCE], faces.of(some), walls.of(some), centres[some], turns[some]))
        return level, edge, terms, parted

    with ThreadPoolExecutor(min(BLOCKS_AT_ONCE, os.cpu_count() or 1)) as threads:
        while todo:
            cad_replay.stop_if_over()
            blocks, todo = todo[:-BLOCKS_AT_ONCE - 1:-1], todo[:-BLOCKS_AT_ONCE]
            after = []
            # read in the blocks' order, whichever ends first: the sums and the stop do not depend on the threads
            for block, (level, edge, terms, parted) in zip(blocks, threads.map(taken, blocks)):
                cubes += len(block[2])
                while len(levels) <= level:
                    levels.append((widest / 2 ** len(levels), {b: [] for b in plc.bodies}))
                for b, term in terms.items():
                    levels[level][1][b].append(term)
                    running[b] += float(edge ** 3 * term.sum())
                after += parted
            if cubes > CUBES_PAST_LIMIT and total(running) > limit:
                return running
            todo += reversed(after)
    return summed()


def _exact_volume6(points):
    """Six times the signed volume of a tetrahedron of four double points, exactly (rationals)."""
    from fractions import Fraction
    a, b, c, d = ([Fraction(float(x)) for x in p] for p in points)
    u, v, w = ([q[i] - a[i] for i in range(3)] for q in (b, c, d))
    return (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
            + u[2] * (v[0] * w[1] - v[1] * w[0]))


def nonpositive(nodes_mm, cells, volumes):
    """The tetrahedra whose volume is not positive (cad_document_v6.md section 8, orientation). A
    floating-point volume that is not clearly positive (at most 1e-9 of its edges' cube, or not
    finite) is recomputed exactly from the mesher's millimetre doubles; only an exact volume <= 0
    counts, so rounding in the float determinant never refuses a valid tetrahedron."""
    p = nodes_mm[cells]
    edge3 = np.max(np.abs(p[:, 1:] - p[:, :1]), axis=(1, 2)) ** 3
    unsure = np.flatnonzero(~np.isfinite(volumes) | (volumes <= 1e-9 * edge3))
    bad = np.zeros(len(cells), dtype=bool)
    for t in unsure:
        bad[t] = not np.all(np.isfinite(p[t])) or _exact_volume6(p[t]) <= 0
    return bad


#: The smallest volume / h_loc^3 a tetrahedron may have (section 8, sliver): below it the conduction
#: matrix is too ill-conditioned for the solve's balance check (measured: failures at 2.9e-17 and
#: below, passes at 4.7e-11 and above).
SLIVER_RATIO = 1e-12

#: meshloom's exception types and the stage of meshing each names (section 8, reason mesher). A
#: RefineError whose message starts with "refinement:" is a failed point insertion; meshloom's other
#: RefineErrors are its point cap, which is CAD_MESH_LIMIT.
MESHER_STAGES = {"RecoveryError": "recovery", "RoundingError": "rounding", "InvalidPLC": "plc", "NotClosed": "plc",
                 "RegionError": "regions", "MeshError": "internal"}


#: the smallest triangle angle (degrees) of a cone or sphere face sampled on its lattice
#: (cad_document_v9.md sections 6 and 7): the cone bounds of the part corpus assume no flatter triangle
#: at the face's rims than inside it, and a sphere's lattice keeps its rows' phases by the same rule
#: (stage 5d). Other curved faces record their smallest angle in the PLC and are not refused by it.
LATTICE_MIN_ANGLE_DEG = 15.0
#: the surfaces whose lattice faces are held to LATTICE_MIN_ANGLE_DEG
ANGLE_SURFACES = ("cone", "sphere")


def _flat_lattice_angle(plc):
    """The first cone or sphere face sampled on its lattice whose smallest angle is below
    LATTICE_MIN_ANGLE_DEG, as (tag, angle), or None."""
    for c in plc.curved_entries:
        if (c.get("sampling") == "lattice" and c.get("surface") in ANGLE_SURFACES
                and c.get("min_angle_deg", 180.0) < LATTICE_MIN_ANGLE_DEG):
            return c["tag"], float(c["min_angle_deg"])
    return None


class Quality(ValueError):
    """A mesh that fails the checks of cad_document_v6.md section 8 (CAD_MESH_QUALITY)."""

    def __init__(self, reason, body, face=None, log=None, **more):
        where = f" on {face}." if face else f" in {body}." if body else "."
        super().__init__(f"The volume mesh fails its {reason} check" + where)
        self.params = dict(reason=reason, **({"body": body} if body else {}), **({"face": face} if face else {}), **more)
        self.log = log      # the mesher's own words, for the log only (never shown)


class TooLarge(ValueError):
    """Meshing stopped at the point cap: more tetrahedra than the Studio limit (CAD_MESH_LIMIT)."""


def _exact_area(solid, tag):
    """The exact area in mm² of the part a PLC tag covers: a contact's area, else its faces' exposed
    parts (cad_document_v6.md section 5; the whole face when nothing covers it). Several faces can
    share one reference (a sweep's side along a path of lines and arcs: one face per segment), and
    the tag covers them all."""
    for c in solid.get("contacts", []):
        if c["tag"] == tag:
            return float(c["area_mm2"])
    body = tag_bodies(tag)[0]
    entry = next(b for b in solid["bodies"] if b["id"] == body)
    # a face without a reference is ?<body>/<n>, n its position in the body's face_table
    areas = [float(f.get("exposed_area_mm2", f["area_mm2"])) for n, f in enumerate(entry["face_table"])
             if f.get("reference") == tag or (tag.startswith("?") and tag == f"?{body}/{n}")]
    if not areas:
        raise ValueError(f"The PLC tag {tag} names no face of the reply.")
    return sum(areas)


#: the most threads a mesh takes; the mesh is the same for any number
MESH_THREADS = 4


def mesh_threads():
    """The mesher's threads: the processors this process may use, at most MESH_THREADS. Studio runs one mesh or solve at a
    time (mesh3d_jobs.claim_slot), so they are not wanted elsewhere."""
    usable = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1
    return min(MESH_THREADS, usable)


def build(solid, doc, settings):
    """Mesh a worker PLC (cad_document_v6.md section 8): every body a region seeded inside it, the
    size field of ``doc`` with ``settings["h_mm"]``, curved facets locked; then the checks after
    meshing. Returns the mesh before the node split (the split depends on the interface states,
    which the mesh key does not cover) in metres, with every PLC tag's triangles."""
    import meshloom

    plc = Plc(solid)
    sizes = SizeField(doc, plc, settings["h_mm"])
    if plc.seeds is None:
        (body,) = plc.bodies
        seeds = {body: _interior_point(plc.points, [plc.points[t] for t in plc.triangles])}
    else:
        seeds = plc.seeds
    # meshloom meshes in the worker's millimetres: scaling the points first would round them and can
    # break the exact coplanarity of a tilted planar facet; the nodes become metres afterwards.
    h = {b: sizes.body_size(b) for b in plc.bodies} if sizes.body_cap else sizes.h
    # version 9 sections 6 and 7: a cone or sphere face on its lattice with a triangle flatter than 15
    # degrees
    flat = _flat_lattice_angle(plc)
    if flat:
        raise Quality("angle", tag_bodies(flat[0])[0], flat[0], min_angle_deg=flat[1])
    try:
        raw = meshloom.generate3d(plc.points, plc.facets, h=h, facet_tags=plc.tags,
                                  region_points=[(seeds[b], b) for b in plc.bodies] + [(p, None) for p in plc.holes],
                                  locked_facets=plc.locked or None, h_field=sizes.field_mm(),
                                  quality=settings["quality"], alpha=settings["alpha"],
                                  max_points=point_cap(HEAT_ELECTRIC_LIMIT), threads=mesh_threads())
    except ValueError as exc:
        kind = type(exc).__name__
        if kind == "RefineError" and not str(exc).startswith("refinement:"):
            raise TooLarge(str(exc)) from None
        stage = "insertion" if kind == "RefineError" else MESHER_STAGES.get(kind)
        if stage is None:
            raise
        # a valid PLC the mesher could not mesh: named by stage, and by body when there is one body
        raise Quality("mesher", plc.bodies[0] if len(plc.bodies) == 1 else None, stage=stage,
                      log=f"{kind}: {exc}") from None
    try:
        mesh = _checked(solid, plc, sizes, raw)
    except Quality as exc:
        # version 9 section 7: only a mesh refused for flat tetrahedra has them removed, and it is then
        # checked again from the start; one that cannot be cleaned, or fails a check, is refused as it was
        cleaned = _without_flat(plc, sizes, raw) if exc.params["reason"] == "sliver" else None
        if cleaned is None:
            raise
        raw = cleaned[0]
        try:
            mesh = dict(_checked(solid, plc, sizes, raw), flat_removed=cleaned[1])
        except Quality:
            raise exc from None
    # version 16 section 17: a study with curved edges, whose PLC gives the points of its round faces' edges
    if "edge_points" not in solid["plc"]:
        return mesh
    middles = _edge_points(solid, plc, raw)              # splitting keeps the given nodes and their numbers
    split = _split_for_curves(solid, plc, sizes, raw)
    if split is not None:
        kept = {k: mesh[k] for k in ("flat_removed",) if k in mesh}
        mesh = dict(_checked(solid, plc, sizes, split[0]), **kept, **split[1])
    nowhere = (math.nan,) * 3
    return dict(mesh, edge_points=dict(
        edges=np.array(list(middles), dtype=np.int64).reshape(-1, 2),
        points_m=np.array([nowhere if p is None else p for p in middles.values()], dtype=float).reshape(-1, 3) * 1e-3,
        round_faces=[t for t in mesh["faces"] if t in plc.curved]))


def _flat_test(plc, sizes, names):
    """``flat(points, region)``: whether a tetrahedron is below SLIVER_RATIO, by explicit formulas (cad_flat)."""
    from . import cad_flat

    def flat(points, region):
        volume = cad_flat.volume6(*points) / 6
        if volume / sizes.body_size(names[region]) ** 3 >= SLIVER_RATIO:       # the size is at most the body's
            return False
        centre = [[sum(p[i] for p in points) / 4 for i in range(3)]]
        size = float(sizes.at(centre, names[region])[0])
        return not volume / size ** 3 >= SLIVER_RATIO
    return flat


def _facet_triangles(raw):
    return [f for faces in raw["facet_faces"] for f in np.asarray(faces, dtype=np.int64).reshape(-1, 3).tolist()]


def _edge_points(solid, plc, raw):
    """The PLC's ``edge_points`` (version 16 section 17.2) by the mesh's nodes: ``{(a, b): point in mm or None}``, a < b, in
    the PLC's order; empty for a study without curved edges."""
    points = solid["plc"].get("edge_points")
    if not points:
        return {}
    at = {int(v): i for i, v in enumerate(np.asarray(raw["node_source"]).tolist()) if 0 <= v < len(plc.points)}
    return {(min(at[a], at[b]), max(at[a], at[b])): None if point is None else tuple(float(v) for v in point)
            for a, b, point in points if a in at and b in at}


def _split_for_curves(solid, plc, sizes, raw):
    """``(raw, {statistic: counts})``: the mesh ready for edges that follow the round faces (cad_round), or None without ``edge_points`` or
    with nothing to do. First no triangle the mesher put on a flat face folds by itself beside a round edge (``unfold``), then no two
    triangles of the skin fold a tetrahedron flat (``split``)."""
    middles = _edge_points(solid, plc, raw)
    if not middles:
        return None
    from . import cad_round

    middles = {e: point for e, point in middles.items() if point is not None}
    flat = _flat_test(plc, sizes, list(raw["region_names"]))
    locked, counts, after = set(plc.locked), {}, raw
    found = cad_round.unfold(raw["nodes"], raw["tetrahedra"], raw["regions"], raw["facet_faces"],
                             [i not in locked for i in range(len(plc.facets))], middles,
                             # the size is at most the body's, so this is no less than ``flat`` asks
                             [SLIVER_RATIO * sizes.body_size(n) ** 3 for n in raw["region_names"]])
    if found is not None:
        after = dict(after, nodes=found[0], tetrahedra=found[1], regions=found[2], facet_faces=found[3])
        counts["curved_unfolded"] = found[4]
    found = cad_round.split(after["nodes"], after["tetrahedra"], after["regions"], _facet_triangles(after), middles, flat)
    if found is not None:
        after = dict(after, nodes=found[0], tetrahedra=found[1], regions=found[2])
        counts["curved_split"] = found[3]
    if not counts:
        return None
    if not _same_boundary(np.asarray(raw["tetrahedra"], dtype=np.int64), np.asarray(after["tetrahedra"], dtype=np.int64),
                          _facet_triangles(after), _facet_triangles(raw)):
        raise ValueError("Preparing the mesh for curved edges changed its faces.")
    return after, counts


def _without_flat(plc, sizes, raw):
    """``(raw, counts)``: the mesher's answer with the tetrahedra below SLIVER_RATIO removed (cad_flat), or None."""
    from . import cad_flat

    facets = _facet_triangles(raw)
    flat = _flat_test(plc, sizes, list(raw["region_names"]))
    found = cad_flat.remove(np.asarray(raw["nodes"], dtype=float).tolist(), np.asarray(raw["tetrahedra"]).tolist(),
                            np.asarray(raw["regions"]).tolist(), facets, flat)
    if found is None:
        return None
    nodes, cells, regions, counts = found
    cells = np.asarray(cells, dtype=np.int64)
    if not _same_boundary(np.asarray(raw["tetrahedra"], dtype=np.int64), cells, facets):
        return None
    return dict(raw, nodes=np.asarray(nodes, dtype=float), tetrahedra=cells, regions=np.asarray(regions)), counts


def _same_boundary(before, after, facets, were=None):
    """Whether every triangle of ``after`` lies in one or two tetrahedra, those in one are the same as in
    ``before``, and every facet triangle is still a triangle of the mesh. ``were``: the facets' triangles of ``before``, when
    those on flat faces were cut anew; the triangles in one tetrahedron may then differ by that."""
    def triangles(cells):
        f = np.sort(cells[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3), axis=1)
        return np.unique(f, axis=0, return_counts=True)
    (was, old), (faces, new) = triangles(before), triangles(after)
    outer = was[old == 1]
    known = set(map(tuple, faces.tolist()))
    now = {tuple(sorted(f)) for f in facets}
    if new.max() > 2 or not now <= known:
        return False
    if were is None:
        return bool(np.array_equal(outer, faces[new == 1]))
    were = {tuple(sorted(f)) for f in were}
    outer, end = set(map(tuple, outer.tolist())), set(map(tuple, faces[new == 1].tolist()))
    return outer - end <= were - now and end - outer <= now - were


def _checked(solid, plc, sizes, raw):
    """The mesh of ``build`` from the mesher's answer, after the checks of version 6 section 8."""
    nodes_mm, cells = np.asarray(raw["nodes"], dtype=float), np.asarray(raw["tetrahedra"], dtype=np.int64)
    nodes = nodes_mm * 1e-3
    regions, names = np.asarray(raw["regions"]), list(raw["region_names"])
    if len(cells) > HEAT_ELECTRIC_LIMIT:                # section 24: a run with a structure checks its own limit
        raise TooLarge("CAD tetrahedron count is outside the Studio mesh limit.")
    volumes = np.linalg.det(nodes_mm[cells][:, 1:] - nodes_mm[cells][:, :1]) / 6
    bad = nonpositive(nodes_mm, cells, volumes)
    for b in plc.bodies:
        if b not in names or not np.any(regions == names.index(b)):
            raise Quality("missing", b)
        if np.any((regions == names.index(b)) & bad):
            raise Quality("orientation", b)
    regions = np.asarray([plc.bodies.index(n) for n in names])[regions]    # region i is plc.bodies[i]
    by_tag = {}
    facet_pairs = solid["plc"].get("facet_pairs")       # cad_document_v16.md section 18.2.1, with --contact-pairs
    pair_rows = {}
    for k, (tag, faces) in enumerate(zip(plc.tags, raw["facet_faces"])):
        faces = np.asarray(faces, dtype=np.int64).reshape(-1, 3)
        by_tag.setdefault(tag, []).append(faces)
        if facet_pairs is not None and tag.startswith("~"):
            # each contact triangle carries the pair of faces of its facet, in the tag's row order
            pair_rows.setdefault(tag, []).append(np.full(len(faces), -1 if facet_pairs[k] is None else facet_pairs[k]))
    by_tag = {t: np.concatenate(v) for t, v in by_tag.items()}
    contact_pairs = {t: np.concatenate(v).astype(np.int64) for t, v in pair_rows.items()}
    plc_areas = plc.tag_areas()
    for tag, faces in by_tag.items():
        if not len(faces):
            raise Quality("missing", tag_bodies(tag)[0], tag)
        p = nodes_mm[faces]
        area = 0.5 * float(np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1).sum())
        if abs(area - plc_areas[tag]) > REL_TOL * plc_areas[tag]:
            raise Quality("area", tag_bodies(tag)[0], tag)
    body_volume = {}
    for i, b in enumerate(plc.bodies):
        v = float(volumes[regions == i].sum())
        exact = plc.measures[b]["volume"]
        bound = REL_TOL * exact + sum(_exact_area(solid, t) * d for t, d in plc.curved.items() if b in tag_bodies(t))
        if abs(v - exact) > bound:
            raise Quality("volume", b)
        body_volume[b] = v
    # sliver: the smallest volume / size(centroid)^3 over each body's tetrahedra
    centroids = nodes_mm[cells].mean(axis=1)
    for i, b in enumerate(plc.bodies):
        mine = np.flatnonzero(regions == i)
        ratio = volumes[mine] / sizes.at(centroids[mine], b) ** 3
        if ratio.min() < SLIVER_RATIO:
            raise Quality("sliver", b, min_ratio=float(ratio.min()))
    areas = {t: 0.5 * float(np.linalg.norm(np.cross(*(nodes_mm[f][:, k] - nodes_mm[f][:, 0] for k in (1, 2))), axis=1).sum())
             for t, f in by_tag.items()}
    return dict(nodes_m=nodes, tetrahedra=cells, regions=regions, bodies=list(plc.bodies), faces=by_tag,
                **({} if facet_pairs is None else dict(contact_pairs=contact_pairs)),
                volumes_mm3=body_volume, min_signed_volume_mm3=float(volumes.min()), areas_mm2=areas)


def split_nodes(mesh, bonded):
    """cad_document_v6.md section 8: each node becomes one copy per group of its tetrahedra joined
    through mesh faces it lies on, tetrahedra of different bodies joined only through a face of a
    bonded contact area (a tag in ``bonded``). Returns the split nodes and tetrahedra, each body's
    outward boundary triangles by tag (a contact tag on both sides) and each copy's original node."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    cells, regions = mesh["tetrahedra"], mesh["regions"]
    count = len(cells)
    local = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]])
    owner = np.repeat(np.arange(count), 4)
    key = np.sort(cells[:, local].reshape(-1, 3), axis=1)
    order = np.lexsort(key.T[::-1])
    key, owner = key[order], owner[order]
    pair = np.nonzero(np.all(key[1:] == key[:-1], axis=1))[0]
    t1, t2, shared = owner[pair], owner[pair + 1], key[pair]
    joined = regions[t1] == regions[t2]
    bonded_faces = {tuple(f) for tag in bonded for f in np.sort(mesh["faces"].get(tag, np.zeros((0, 3), np.int64)), axis=1)}
    cross = np.nonzero(~joined)[0]
    if len(cross) and bonded_faces:
        joined[cross] = [tuple(shared[i]) in bonded_faces for i in cross]
    t1, t2, shared = t1[joined], t2[joined], shared[joined]

    def corner(t, n):
        return 4 * t + np.argmax(cells[t] == n[:, None], axis=1)

    rows = np.concatenate([corner(t1, shared[:, k]) for k in range(3)])
    cols = np.concatenate([corner(t2, shared[:, k]) for k in range(3)])
    graph = coo_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(4 * count, 4 * count))
    _, label = connected_components(graph, directed=False)
    # Corners of different original nodes are never joined, so each label is one copy of one node.
    _, new_cells = np.unique(label, return_inverse=True)
    new_cells = new_cells.reshape(count, 4)
    source = np.zeros(int(new_cells.max()) + 1, dtype=np.int64)
    source[new_cells.ravel()] = cells.ravel()
    # each tagged triangle's tetrahedra (one, or two across a contact area), in the order of the tag's rows and,
    # for a row, of the tetrahedra (as ``key`` holds them after the stable sort)
    ids, inverse = np.unique(np.concatenate([key] + [np.sort(t, axis=1) for t in mesh["faces"].values()]),
                             axis=0, return_inverse=True)
    inverse = inverse.ravel()
    key_ids, start = inverse[:len(key)], len(key)
    first = np.searchsorted(key_ids, np.arange(len(ids)), side="left")
    many = np.searchsorted(key_ids, np.arange(len(ids)), side="right") - first
    nodes = mesh["nodes_m"]
    sides = {}
    for tag, tri in mesh["faces"].items():
        tri = np.asarray(tri, dtype=np.int64).reshape(-1, 3)
        face = inverse[start:start + len(tri)]
        start += len(tri)
        rows = np.repeat(np.arange(len(tri)), many[face])
        t = owner[np.repeat(first[face], many[face]) + (np.arange(len(rows)) - np.repeat(np.cumsum(many[face]) - many[face], many[face]))]
        f = tri[rows]
        equal = cells[t][:, None, :] == f[:, :, None]                      # (M, 3 face nodes, 4 corners)
        copy = np.take_along_axis(new_cells[t], equal.argmax(axis=2), axis=1)
        apex = nodes[cells[t][np.arange(len(t)), (~equal.any(axis=1)).argmax(axis=1)]]
        p = nodes[f]
        inward = np.einsum("md,md->m", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), apex - p[:, 0]) > 0
        copy[inward] = copy[inward][:, [0, 2, 1]]                         # wind outward
        body = regions[t]
        for b in dict.fromkeys(body.tolist()):
            sides.setdefault(mesh["bodies"][b], {})[tag] = copy[body == b]
    sides = {b: {t: np.asarray(v, dtype=np.int64) for t, v in tags.items()} for b, tags in sides.items()}
    return dict(nodes_m=nodes[source], tetrahedra=new_cells, regions=regions, bodies=mesh["bodies"],
                sides=sides, source=source)


THERMAL = ("fixed_temperature", "convection", "heat_flux")


def _refused(code, message, **params):
    return dict(ok=False, code=code, refused=message, **({"params": params} if params else {}))


def _positive(value):
    return (not isinstance(value, bool) and isinstance(value, (int, float, Decimal))
            and math.isfinite(float(value)) and float(value) > 0)


def run_settings(h_mm, curve_tolerance_mm=None):
    """The meshing settings of a run (cad_document_v6.md section 8), or a refusal."""
    if not _positive(h_mm):
        return None, _refused("CAD_MESH_SIZE", "Provide a positive target size in mm.")
    settings = dict(h_mm=float(h_mm))
    if curve_tolerance_mm is not None:
        if not _positive(curve_tolerance_mm) or float(curve_tolerance_mm) > float(h_mm):
            return None, _refused("CAD_MESH_SIZE", "Provide a curve tolerance in mm that is positive and at most the target size.")
        settings["curve_tolerance_mm"] = float(curve_tolerance_mm)
    return settings, None


#: test hook (cad_document_v15.md section 13, TR7): None, or ``hook(solid, settings) -> solid`` applied to every
#: cad_document_v15.md section 13, TR7 and TR6b: a test hook on the per-face depth bounds that section 9.4's
#: transfer limit reads, ``TRANSFER_DEPTH_HOOK(mesh_role, {tag: bound_mm}) -> {tag: bound_mm}``, called once per
#: mesh of a run on several meshes, with the mesh's first part (``"electric"``, ``"heat"`` or ``"structure"``)
#: and its PLC's curved tags, when the limit's bounds are computed, and only there: the mesh, its key, its
#: checks and ``deviation_mm`` keep the PLC's own reply. No route sets it; a test sets it to inject a fault,
#: such as the heat mesh's cylinder bound replaced by 0.
TRANSFER_DEPTH_HOOK = None


def _replay_plc(doc, settings, **options):
    """The worker's --plc replay with the run's sizes (cad_document_v6.md section 8); ``options`` go to ``replay``."""
    return cad_replay.replay(doc, for_mesh=True, h_mm=settings["h_mm"],
                             curve_tolerance_mm=settings.get("curve_tolerance_mm"), **options)


#: cad_document_v15.md section 9.4: a torus's or a free-form face's bound is its deviation_mm times this margin
#: (empirical: the registered corpora measured at most 1.058 on a torus, 1.002 on a free-form face)
DEPTH_MARGIN = 1.10
#: a sphere face's fit is taken when its residual (the largest vertex offset from the fitted sphere) is at most
#: this, in mm
SPHERE_FIT_MM = 1e-6


def _closest_on_triangles(p, a, b, c):
    """The point of each triangle (a, b, c) nearest the point p (all (n, 3)): Ericson's regions, in closed form."""
    ab, ac, ap = b - a, c - a, p - a
    d1, d2 = (ab * ap).sum(1), (ac * ap).sum(1)
    bp = p - b
    d3, d4 = (ab * bp).sum(1), (ac * bp).sum(1)
    cp = p - c
    d5, d6 = (ab * cp).sum(1), (ac * cp).sum(1)
    va, vb, vc = d3 * d6 - d5 * d4, d5 * d2 - d1 * d6, d1 * d4 - d3 * d2
    out = np.empty_like(p)
    done = np.zeros(len(p), dtype=bool)

    def take(mask, value):
        mask = mask & ~done
        out[mask] = value[mask]
        done[mask] = True

    take((d1 <= 0) & (d2 <= 0), a)
    take((d3 >= 0) & (d4 <= d3), b)
    with np.errstate(divide="ignore", invalid="ignore"):
        take((vc <= 0) & (d1 >= 0) & (d3 <= 0), a + (d1 / (d1 - d3))[:, None] * ab)
        take((d6 >= 0) & (d5 <= d6), c)
        take((vb <= 0) & (d2 >= 0) & (d6 <= 0), a + (d2 / (d2 - d6))[:, None] * ac)
        take((va <= 0) & (d4 - d3 >= 0) & (d5 - d6 >= 0), b + ((d4 - d3) / ((d4 - d3) + (d5 - d6)))[:, None] * (c - b))
        denom = 1.0 / (va + vb + vc)
        take(np.ones(len(p), dtype=bool), a + (vb * denom)[:, None] * ab + (vc * denom)[:, None] * ac)
    return out


def sphere_bound_mm(points, triangles):
    """Section 9.4's exact bound of a sphere face from its PLC vertices and triangles (mm), or None when the
    fit fails: fewer than four vertices off one plane, or a residual above SPHERE_FIT_MM."""
    v = points[np.unique(triangles)]
    if len(v) < 4:
        return None
    centred = v - v.mean(axis=0)
    s = np.linalg.svd(centred, compute_uv=False)
    if s[2] <= 1e-12 * s[0]:
        return None
    a = np.c_[2.0 * v, np.ones(len(v))]
    sol, *_ = np.linalg.lstsq(a, (v * v).sum(axis=1), rcond=None)
    c = sol[:3]
    radius = math.sqrt(sol[3] + c @ c)
    residual = float(np.abs(np.linalg.norm(v - c, axis=1) - radius).max())
    if residual > SPHERE_FIT_MM:
        return None
    t = points[triangles]
    near = _closest_on_triangles(np.repeat(c[None], len(t), axis=0), t[:, 0], t[:, 1], t[:, 2])
    return float((radius - np.linalg.norm(near - c, axis=1)).max()) + residual


def face_bounds(solid):
    """{tag: bound_mm} of a --plc reply's curved faces (section 9.4), by their ``surface``."""
    plc = Plc(solid)
    out = {}
    for entry in plc.curved_entries:
        tag, deviation, kind = entry["tag"], float(entry["deviation_mm"]), entry.get("surface", "other")
        if kind in ("plane", "cylinder", "cone"):
            out[tag] = deviation
            continue
        bound = None
        if kind == "sphere":
            triangles = np.concatenate([plc.triangles[i] for i in plc.tag_facets.get(tag, [])] or [np.empty((0, 3), int)])
            bound = sphere_bound_mm(np.asarray(plc.points, dtype=float), triangles) if len(triangles) else None
        out[tag] = bound if bound is not None else deviation * DEPTH_MARGIN
    return out


def transfer_depths(solid, mesh_role):
    """{tag: bound_mm} of a --plc reply's curved faces as section 9.4's transfer limit reads them
    (``face_bounds``), through ``TRANSFER_DEPTH_HOOK`` when a test sets it."""
    out = face_bounds(solid)
    if TRANSFER_DEPTH_HOOK is not None:
        out = {t: float(v) for t, v in TRANSFER_DEPTH_HOOK(mesh_role, dict(out)).items()}
    return out


def faces_of_solid(solid):
    """{reference or ?<body>/<n>: face table entry} over every body of a protocol 4 or 5 reply, n the
    face's position in its body's face_table (cad_document_v5.md section 10, as the PLC tags it)."""
    out = {}
    for b in solid["bodies"]:
        for n, f in enumerate(b["face_table"]):
            out[f.get("reference") or f"?{b['id']}/{n}"] = f
    return out


def interface_refusal(doc, solid):
    """CAD_CONDITION_INTERFACE: a thermal condition on a face with no exposed part (section 5)."""
    faces = faces_of_solid(solid)
    for c in doc.get("conditions", []) if isinstance(doc, dict) else []:
        if c.get("kind", "fixed_temperature") not in THERMAL:
            continue
        for face in c.get("faces", []):
            entry = faces.get(face)
            if entry is not None and entry.get("exposed_area_mm2", entry["area_mm2"]) == 0:
                return _refused("CAD_CONDITION_INTERFACE", f"Face {face} lies wholly in a contact between bodies; "
                                "a thermal condition needs an exposed face.", face=face, condition=c.get("id"))
    return None


#: The condition kinds each part of a run solves with (cad_parts.ORDER): those whose faces must carry triangles.
PART_CONDITIONS = {"electric": ("potential", "current"), "heat": THERMAL,
                   "structure": ("fixed", "displacement", "symmetry", "pressure", "force")}


def no_triangle_refusal(doc, volume_mesh, parts, contacts=None):
    """CAD_MESH_UNSUPPORTED ``no_triangle`` (cad_document_v16.md section 11), or None: a condition of one of ``parts``
    (``PART_CONDITIONS``) whose face got no triangle of ``volume_mesh``. A face with an exposed area can get none (a
    very small face the mesher leaves without one), and a condition on it would act on nothing: the solve would
    fail without naming it. Checked after meshing, before the solve, in the document's order of conditions and
    faces. ``contacts`` (the reply's, with the contact pairs of cad_document_v16.md section 18.2.1): a face also
    carries the contact triangles of the pairs it lies in."""
    kinds = {k for p in parts for k in PART_CONDITIONS.get(p, ())}
    faces = volume_mesh.get("boundary_faces", {})
    carried_own = lambda face: bool(faces.get(face)) and len(base64.b64decode(faces[face])) > 0
    paired = set()
    rows = volume_mesh.get("contact_pairs", {})
    for contact in contacts or []:
        if contact["tag"] in rows:
            present = set(np.frombuffer(base64.b64decode(rows[contact["tag"]]), dtype="<i4").tolist())
            for k, pair in enumerate(contact.get("faces", [])):
                if k in present:
                    paired.update(pair)
    carried = lambda face: carried_own(face) or face in paired
    for c in doc.get("conditions", []) if isinstance(doc, dict) else []:
        if c.get("kind", "fixed_temperature") not in kinds:
            continue
        for face in c.get("faces", []):
            if not carried(face):
                return _refused("CAD_MESH_UNSUPPORTED", f"Face {face} of condition {c.get('id')} gets no triangle in the "
                                "volume mesh, so the condition would act on nothing. Take the face out of the condition, "
                                "or mesh with a smaller size.", reason="no_triangle", face=face, condition=c.get("id"))
    return None


def prepare(doc, h_mm=None, curve_tolerance_mm=None, model=None, edge_points=False, contact_pairs=False):
    """The checks before meshing that the mesh and heat routes share (cad_document_v6.md section 9):
    CAD_UNRESOLVED, the settings, the worker's --plc replay of ``doc`` (CAD_MESH_UNSUPPORTED and the
    document's own refusals), CAD_CONDITION_INTERFACE. ``model`` is the version 6 form whose sizes and
    conditions apply (``doc`` itself by default); ``edge_points`` asks for the points of curved edges
    (cad_document_v16.md section 17). Returns (prepared, None) or (None, refusal)."""
    model = doc if model is None else model
    from .cad_heat import unresolved_refusal  # cad_heat imports this module
    blocked = unresolved_refusal(doc)  # cad_document_v4.md section 6: an unresolved condition blocks meshing
    if blocked:
        return None, blocked
    settings, refusal = run_settings(h_mm, curve_tolerance_mm)
    if refusal:
        return None, refusal
    try:
        import meshloom
    except ImportError:
        return None, _refused("CAD_MESHER", "Install meshloom with its compiled kernel to generate a mesh.")
    if not meshloom.kernel_available():
        return None, _refused("CAD_MESHER", "The compiled meshloom kernel is unavailable.")
    solid = _replay_plc(doc, settings, **(dict(edge_points=True) if edge_points else {}),
                        **(dict(contact_pairs=True) if contact_pairs else {}))
    if not solid["ok"]:
        return None, solid
    refusal = interface_refusal(model, solid)
    if refusal:
        return None, refusal
    settings.update(quality="practical", alpha=meshloom.ALPHA)
    prepared = dict(doc=model, solid=solid, settings=settings)
    refusal = gap_refusal(prepared)
    return (None, refusal) if refusal else (prepared, None)


def _size_inputs(doc):
    """What of the document the mesh depends on beside the PLC: the body mesh sizes and the mesh_size
    conditions with their faces, in millimetres (cad_document_v6.md section 8, mesh key)."""
    scale = UNIT_MM[doc.get("unit", "mm")]
    return dict(unit="mm",
                bodies=[dict(body=e["body"], mesh_size=float(e["mesh_size"]) * scale)
                        for e in doc.get("bodies", []) if "mesh_size" in e],
                conditions=[dict(kind="mesh_size", size=float(c["size"]) * scale, faces=list(c["faces"]))
                            for c in doc.get("conditions", []) if c.get("kind") == "mesh_size"])


def _identity(prepared):
    """``(identity, versions)``: what the mesh key is made of."""
    import meshloom

    solid, settings = prepared["solid"], prepared["settings"]
    versions = dict(cad_kernel=solid["kernel_commit"], cad_protocol=solid["protocol"],
                    plc=solid["plc"].get("version", 1), adapter=ADAPTER_VERSION,
                    meshloom=meshloom.__version__, meshloom_kernel=meshloom.kernel_version())
    # the contact pairs (cad_document_v16.md section 18.2.1) do not change the mesh and stay out of its key
    plc = {k: v for k, v in solid["plc"].items() if k != "facet_pairs"}
    return dict(versions=versions, settings=settings, plc=plc, sizes=_size_inputs(prepared["doc"])), versions


def mesh_key(prepared):
    identity, versions = _identity(prepared)
    return hashlib.sha256(json.dumps(identity, sort_keys=True, separators=(",", ":")).encode()).hexdigest(), versions


def _pack_mesh(mesh, solid, key):
    """The JSON form of ``build``'s mesh, and the display of its exposed faces."""
    pack = cad_replay._packed
    nodes, bodies = mesh["nodes_m"], mesh["bodies"]
    shown = [t for t in mesh["faces"] if not t.startswith("~")]
    region_of = {t: bodies.index(tag_bodies(t)[0]) for t in shown}
    triangles = [mesh["faces"][t] for t in shown]
    surface = np.concatenate(triangles)
    used, local = np.unique(surface, return_inverse=True)
    arrays = dict(nodes=nodes, surface_nodes=used, surface_triangles=local.reshape(-1, 3),
                  surface_faces=np.concatenate([np.full(len(f), i) for i, f in enumerate(triangles)]),
                  surface_regions=np.concatenate([np.full(len(f), region_of[t]) for t, f in zip(shown, triangles)]))
    lo = np.min([b["measure"]["bbox"]["min"] for b in solid["bodies"]], axis=0) * 0.001
    hi = np.max([b["measure"]["bbox"]["max"] for b in solid["bodies"]], axis=0) * 0.001
    view = dict(origin_m=((hi + lo) / 2).tolist(), half_extent_m=((hi - lo) / 2).tolist(), metres_per_unit=0.001,
                unit="mm", regions=[dict(name=b, void=False) for b in bodies],
                faces=[dict(id=i, axis=None, minus=[tag_bodies(t)[0]], plus=[], names=[t] if _shown(t) else [])
                       for i, t in enumerate(shown)])
    cad = {b["id"]: b["measure"]["volume"] for b in solid["bodies"]}
    stats = dict(nodes=int(len(nodes)), tetrahedra=int(len(mesh["tetrahedra"])),
                 volume_mm3=float(sum(mesh["volumes_mm3"].values())), cad_volume_mm3=float(sum(cad.values())),
                 min_signed_volume_mm3=mesh["min_signed_volume_mm3"],
                 bodies={b: dict(tetrahedra=int(np.count_nonzero(mesh["regions"] == i)),
                                 volume_mm3=mesh["volumes_mm3"][b], cad_volume_mm3=cad[b])
                         for i, b in enumerate(bodies)})
    if "flat_removed" in mesh:               # only a mesh that would have been refused has them (version 9 section 7)
        stats["flat_removed"] = dict(mesh["flat_removed"])
    if "curved_split" in mesh:               # only a study with curved edges, where a tetrahedron needed it (version 16 section 17)
        stats["curved_split"] = dict(mesh["curved_split"])
    if "curved_unfolded" in mesh:            # and one where a flat face's triangle beside a round edge did
        stats["curved_unfolded"] = dict(mesh["curved_unfolded"])
    display = mesh3d_jobs.pack_surface_view(view, arrays, dict(region_names=bodies, stats=stats,
                                                              diagnostics=[], estimate=None), key)
    exact = {t: _exact_area(solid, t) for t in mesh["faces"]}
    boundaries = [dict(name=_shown(t), triangles=int(len(f)), area_mm2=mesh["areas_mm2"][t], cad_area_mm2=exact[t])
                  for t, f in mesh["faces"].items() if not t.startswith("~")]
    return dict(stats=stats, display=display, boundaries=boundaries,
                volume_mesh=dict(nodes_m=pack(nodes, "<f8"), tetrahedra=pack(mesh["tetrahedra"], "<u4"),
                                 regions=pack(mesh["regions"], "<u4"), region_names=bodies,
                                 boundary_faces={t: pack(f, "<u4") for t, f in mesh["faces"].items()},
                                 volumes_mm3=mesh["volumes_mm3"],
                                 **({} if "contact_pairs" not in mesh else dict(contact_pairs={
                                     t: pack(v, "<i4") for t, v in mesh["contact_pairs"].items()})),
                                 **({} if "edge_points" not in mesh else dict(edge_points=dict(
                                     edges=pack(mesh["edge_points"]["edges"], "<u4"),
                                     points_m=pack(mesh["edge_points"]["points_m"], "<f8"),
                                     round_faces=mesh["edge_points"]["round_faces"])))))


def unpack_mesh(volume_mesh):
    """``build``'s mesh from its JSON form."""
    arr = lambda e, d: np.frombuffer(base64.b64decode(e), dtype=d)
    return dict(nodes_m=arr(volume_mesh["nodes_m"], "<f8").reshape(-1, 3),
                tetrahedra=arr(volume_mesh["tetrahedra"], "<u4").astype(np.int64).reshape(-1, 4),
                regions=arr(volume_mesh["regions"], "<u4").astype(np.int64), bodies=list(volume_mesh["region_names"]),
                faces={t: arr(f, "<u4").astype(np.int64).reshape(-1, 3) for t, f in volume_mesh["boundary_faces"].items()},
                volumes_mm3=volume_mesh["volumes_mm3"],
                **({} if "contact_pairs" not in volume_mesh else dict(contact_pairs={
                    t: arr(v, "<i4").astype(np.int64) for t, v in volume_mesh["contact_pairs"].items()})),
                **({} if "edge_points" not in volume_mesh else dict(edge_points=dict(
                    edges=arr(volume_mesh["edge_points"]["edges"], "<u4").astype(np.int64).reshape(-1, 2),
                    points_m=arr(volume_mesh["edge_points"]["points_m"], "<f8").reshape(-1, 3),
                    round_faces=list(volume_mesh["edge_points"]["round_faces"])))))


def edge_count(tetrahedra):
    """The distinct edges of the tetrahedra (T, 4): the edge nodes of their ten-node lift (cad_document_v16.md
    section 15.2)."""
    tets = np.asarray(tetrahedra, dtype=np.int64)
    pairs = np.sort(tets[:, [[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]]].reshape(-1, 2), axis=1)
    return int(len(np.unique(pairs[:, 0] * (int(tets.max(initial=0)) + 1) + pairs[:, 1])))


def listed_share(prepared, listed):
    """The expected tetrahedra of the ``listed`` bodies (``body_shares``; a curved study's times
    ``cad_limits.CURVED_TETRAHEDRA``, as the whole estimate) and their volume term: ``(share, volume)``."""
    key = _counts_key(prepared)
    counted = _counted(key)
    if "shares" not in counted:
        plc = _plc_of(prepared)
        sizes = SizeField(prepared["doc"], plc, prepared["settings"]["h_mm"])
        shares = body_shares(plc, sizes)
        volumes = {b: TETRAHEDRA_PER_BODY_VOLUME * plc.measures[b]["volume"] / sizes.body_size(b) ** 3 for b in plc.bodies}
        counted = dict(counted, shares=shares, volumes=volumes)
        _keep_counts(key, **counted)
    keep = set(listed)
    share = sum(v for b, v in counted["shares"].items() if b in keep)
    if "edge_points" in prepared["solid"]["plc"]:
        from . import cad_limits
        share *= cad_limits.CURVED_TETRAHEDRA
    return share, sum(v for b, v in counted["volumes"].items() if b in keep)


def counted_volume(prepared):
    """The volume term of the whole model's count (``limits_before_meshing``, which counts it first)."""
    return _counted(_counts_key(prepared))["volume"]


def least_reach(prepared, body, held):
    """A lower bound, before meshing, of how far ``body`` reaches from its supports in units of its smallest extent
    (``galerkin``'s ``support_reach`` on the mesh): ``held`` is three sets of face tags, those that prescribe each
    displacement component. Every corner of the body is a node, and no held node is nearer to it than the box round its
    face. Infinite where a component is held nowhere, 0.0 for a body without thickness."""
    plc = _plc_of(prepared)
    corners = plc.points[np.unique(np.concatenate([plc.triangles[i].ravel() for i in plc.body_facets[body]]))]
    extent = float(np.ptp(corners, axis=0).min())
    if not extent > 0.0:
        return 0.0
    furthest = 0.0
    for tags in held:
        nearest = np.full(len(corners), np.inf)
        for tag in tags:
            own = plc.tag_triangles(tag).reshape(-1, 3)
            if len(own):
                away = np.maximum(np.maximum(own.min(axis=0) - corners, corners - own.max(axis=0)), 0.0)
                nearest = np.minimum(nearest, np.linalg.norm(away, axis=1))
        furthest = max(furthest, float(nearest.max()))
    return furthest / extent


#: the solve kinds (cad_limits.solve_kinds) of a structure: a structural solve and, cad_document_v17.md section 6, the modes
STRUCTURE_KINDS = ("structural", "modes")


def split_kinds(kinds):
    """``(heat and electric kinds, structure kinds)`` of a run's ``cad_limits.solve_kinds``."""
    return [k for k in kinds if not k.startswith(STRUCTURE_KINDS)], [k for k in kinds if k.startswith(STRUCTURE_KINDS)]


def structured(kinds):
    """Whether a run of ``cad_limits.solve_kinds`` ``kinds`` solves a structure (section 24: ``STRUCTURE_LIMIT``)."""
    return kinds is not None and any(k.startswith(STRUCTURE_KINDS) for k in kinds)


def element_limits(kinds=None):
    """Section 24: ``(before, after)``, the tetrahedra past which a run of the solves ``kinds`` is refused before
    meshing (the estimate) and on the mesh itself. A run with a structure in it takes STRUCTURE_LIMIT for
    both; any other run, and the mesh route (``kinds`` None), take
    HEAT_ELECTRIC_LIMIT on the mesh and BEFORE_MESHING_ALLOWANCE times it before meshing."""
    if structured(kinds):
        return STRUCTURE_LIMIT, STRUCTURE_LIMIT
    return BEFORE_MESHING_ALLOWANCE * HEAT_ELECTRIC_LIMIT, HEAT_ELECTRIC_LIMIT
#: cad_document_v16.md section 21: the curve tolerance the worker builds the PLC at when a run gives none (0.1 mm, or h
#: where that is smaller: tools/studio_cad/plc.rs DEFAULT_CURVE_TOLERANCE_MM)
DEFAULT_CURVE_TOLERANCE_MM = 0.1


def _curved_factor(prepared):
    """A curved study's (version 16 section 17) edges' mesh has more tetrahedra than the straight one's."""
    if "edge_points" in prepared["solid"]["plc"]:
        from . import cad_limits
        return cad_limits.CURVED_TETRAHEDRA
    return 1.0


def resolved_curve_tolerance(settings):
    """The curve tolerance the worker builds the PLC at: the run's, else DEFAULT_CURVE_TOLERANCE_MM or h."""
    return settings.get("curve_tolerance_mm", min(DEFAULT_CURVE_TOLERANCE_MM, settings["h_mm"]))


def limit_counts(prepared, counted):
    """The keys cad_document_v16.md section 21 adds to CAD_MESH_LIMIT ``elements``: the counts behind the estimate
    (before a curved study's factor), whether the count is whole, the curved surfaces' share of it, and the run's
    target size and curve tolerance."""
    settings = prepared["settings"]
    return dict(tetrahedra=math.ceil(counted["estimate"]), volume_tetrahedra=math.ceil(counted["volume"]),
                whole=bool(counted.get("whole", False)), h_mm=settings["h_mm"],
                curve_tolerance_mm=resolved_curve_tolerance(settings), **_share_key(counted))


def _share_key(counted):
    """``{graded_share}``, the curved surfaces' share of the count rounded to three digits, when it was counted."""
    share = counted.get("graded_share")
    return {} if share is None else {"graded_share": round(float(share), 3)}


def run_timeout():
    """CAD_RUN_TIMEOUT (cad_document_v10.md section 10)."""
    return _refused("CAD_RUN_TIMEOUT", "The study run exceeded its time limit.")


def limits_before_meshing(prepared, solve=None, listed=None):
    """``_limits_before_meshing``; a run that passes its time limit while its elements are counted is refused for it."""
    try:
        return _limits_before_meshing(prepared, solve, listed)
    except cad_replay.OutOfTime:
        return None, run_timeout()


def _limits_before_meshing(prepared, solve, listed):
    """``(estimate, None)`` or ``(None, refusal)``: CAD_MESH for a PLC that cannot be estimated, then
    CAD_MESH_LIMIT ``elements`` (the expected tetrahedra against ``element_limits``' first value for ``solve``'s kinds,
    section 24) and, with ``solve`` ``(kinds, steps)`` or ``(kinds, steps, once)`` (``cad_study.solves_once``), ``memory``
    (cad_document_v12.md section 8). A curved study's estimate (its PLC
    has ``edge_points``) is ``cad_limits.CURVED_TETRAHEDRA`` times the straight one's. The counts are kept
    (_counts) and compared with the limits each time. One over the limit is kept like any
    other, with the ``stop`` it was counted to: where it stopped part way, only a count to the same stop is the same."""
    key = _counts_key(prepared)
    counted = _counted(key)
    if counted.get("stop") != COUNT_STOP:
        try:
            plc = _plc_of(prepared)
            sizes = SizeField(prepared["doc"], plc, prepared["settings"]["h_mm"])
            counted = {}
            estimate_tetrahedra(plc, sizes, COUNT_STOP, counted)
        except ValueError as exc:
            return None, _refused("CAD_MESH", str(exc))
        _keep_counts(key, stop=COUNT_STOP, **counted)
    estimate = counted["estimate"] * _curved_factor(prepared)
    before, after = element_limits(solve[0] if solve is not None else None)
    if estimate > before:
        # a whole count of tetrahedra (cad_document_v12.md section 8); the limit is whole, so the verdict is that of
        # the unrounded estimate; the keys of cad_document_v16.md section 21 follow, and section 24's estimate_limit
        # where the estimate is compared with more than the limit
        return None, _refused("CAD_MESH_LIMIT", "Estimated tetrahedron count exceeds the Studio limit.",
                              reason="elements", estimate=math.ceil(estimate), limit=after,
                              **({} if before == after else {"estimate_limit": math.floor(before)}),
                              **limit_counts(prepared, counted))
    if solve is not None:
        from . import cad_limits
        if listed is None:
            refusal = cad_limits.before_meshing_refusal(estimate, *solve, volume=counted["volume"], **_share_key(counted))
        else:
            # cad_document_v16.md section 18.5, as on several meshes: the heat on the whole model, the elastic solve
            # on the listed bodies' share
            kinds, steps, once = (*solve, False)[:3]
            heat, structure = split_kinds(kinds)
            share, volume = listed_share(prepared, listed)
            refusal = (cad_limits.before_meshing_refusal(estimate, heat, steps, volume=counted["volume"],
                                                         **_share_key(counted)) if heat
                       else None) or cad_limits.before_meshing_refusal(share, structure, steps, once, volume=volume,
                                                                       **_share_key(counted))
        if refusal:
            if (refusal.get("params") or {}).get("reason") == "memory":
                # cad_document_v16.md section 21: the memory refusal carries the elements refusal's counts, which say
                # whether a larger size or the curve tolerance lowers the count the memory comes from
                refusal = dict(refusal, params=dict(limit_counts(prepared, counted), **refusal["params"]))
            return None, refusal
    return estimate, None


def after_meshing_counts(result, prepared, estimate):
    """cad_document_v16.md section 21: the mesher's own cap (CAD_MESH_LIMIT with no params, the mesh having passed
    HEAT_ELECTRIC_LIMIT, where the mesher stops for every run (section 24), although its count was within it) gains the elements refusal's keys: ``reason``
    ``elements``, ``after_meshing`` true, the count before meshing as ``estimate``, the ``limit`` and ``limit_counts``.
    Any other answer, or one whose counts are no longer kept, is returned as it is."""
    if result.get("ok") or result.get("code") != "CAD_MESH_LIMIT" or result.get("params"):
        return result
    counted = _counted(_counts_key(prepared))
    if "estimate" not in counted:
        return result
    return dict(result, params=dict(reason="elements", after_meshing=True, estimate=math.ceil(estimate),
                                    limit=HEAT_ELECTRIC_LIMIT, **limit_counts(prepared, counted)))


def mesh(prepared, *, jobs, solve=None, fresh=False, listed=None):
    """CAD_MESH_LIMIT, then the mesh (cached by its key) and CAD_MESH_QUALITY (section 8). With ``solve``
    ``(kinds, steps)`` of the run (``cad_limits.solve_kinds``), CAD_MESH_LIMIT ``memory`` follows the
    element check (cad_document_v12.md section 8), and a mesh, kept or made, of more tetrahedra than a run with a
    structure takes is refused for it (``structure_limit_refusal``, section 24). ``fresh`` (a run asked to reuse
    nothing, cad_stage7d2.md section 6) makes the mesh again even when one of its key is kept, and keeps the new one."""
    try:
        estimate, refusal = limits_before_meshing(prepared, solve, listed)
    except cad_replay.Cancelled:                             # the run was cancelled while the elements were counted
        return cad_replay.cancelled()
    if refusal:
        return refusal
    built = _meshed(prepared, jobs, fresh, estimate)
    if not built["ok"]:
        return with_smaller_size(built, prepared, estimate, element_limits(solve[0] if solve is not None else None)[1])
    if solve is not None:
        refusal = structure_limit_refusal(solve[0], built["stats"]["tetrahedra"])
        if refusal:
            return refusal
    return built


#: cad_document_v16.md section 21.5: a triangle on a flat face of a thin wall is thin below THIN_FAN_DEG degrees and long
#: above THIN_FAN_LENGTH times the target size, so that the target size, not the part's detail, sets its length; a smaller
#: size is worth trying where at least THIN_FAN_SHARE of those faces' triangles are both. Three public parts refused at a
#: tenth of their diagonal have 0.069 to 0.078; at a twentieth, where they mesh, 0.011 to 0.013.
THIN_FAN_DEG = 5.0
THIN_FAN_LENGTH = 0.5
THIN_FAN_SHARE = 0.05
#: the smaller size the count is asked of: this many times the target size
SMALLER_SIZE = 0.5


def thin_fan_share(plc, sizes, bodies):
    """The share of the triangles on the flat faces of thin walls of ``bodies`` that are thin and as long as the target size
    lets them be (THIN_FAN_DEG, THIN_FAN_LENGTH). A body meshed at a size of its own below the target is left out: a
    smaller target would not change it. 0 without such faces."""
    tags = {t for b in bodies if sizes.body_size(b) >= sizes.h for t in _flat_locked(plc, b)}
    if not tags:
        return 0.0
    tri = np.concatenate([plc.tag_triangles(t) for t in sorted(tags)])
    sides = np.sort(np.stack([np.linalg.norm(tri[:, i] - tri[:, j], axis=1) for i, j in ((0, 1), (1, 2), (2, 0))], axis=1), axis=1)
    longest = sides[:, 2]
    twice_area = np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1)
    # the smallest angle lies between the two longer sides
    thin = twice_area < math.sin(math.radians(THIN_FAN_DEG)) * sides[:, 1] * longest
    return float(np.mean(thin & (longest > THIN_FAN_LENGTH * sizes.h)))


def with_smaller_size(refusal, prepared, estimate, limit):
    """cad_document_v16.md section 21.5: a mesh refused for nearly flat tetrahedra (CAD_MESH_QUALITY ``sliver``), or stopped
    at the meshing time limit (CAD_MESH_TIMEOUT), where the same triangles hold the mesher up, gains
    ``smaller_size`` true and ``h_mm``, the size it was refused at, where thin triangles on the flat faces of thin walls
    come from that size (``thin_fan_share`` of the refused body, or of all where time ran out) and the count before meshing, ``estimate``, and the same
    surface counted at SMALLER_SIZE times that size are within ``limit``, the run's tetrahedra. Only the answer changes, never whether a mesh is refused; no size is named and none
    is promised to mesh. Any other answer is returned as it is."""
    params = refusal.get("params") or {}
    sliver = refusal.get("code") == "CAD_MESH_QUALITY" and params.get("reason") == "sliver"
    if not (sliver or refusal.get("code") == "CAD_MESH_TIMEOUT") or estimate > limit:
        return refusal
    try:
        plc = _plc_of(prepared)
        h = prepared["settings"]["h_mm"]
        if thin_fan_share(plc, SizeField(prepared["doc"], plc, h), [params["body"]] if sliver else plc.bodies) < THIN_FAN_SHARE:
            return refusal
        smaller = SizeField(prepared["doc"], plc, SMALLER_SIZE * h)
        if estimate_tetrahedra(plc, smaller, limit) * _curved_factor(prepared) > limit:
            return refusal
    except cad_replay.Cancelled:
        return cad_replay.cancelled()
    except (cad_replay.OutOfTime, ValueError):               # the advice is never worth losing the refusal for
        return refusal
    return dict(refusal, refused=f"{refusal['refused']} A mesh size smaller than {h:g} mm may also be worth trying.",
                params=dict(params, smaller_size=True, h_mm=h))


def structure_limit_refusal(kinds, tetrahedra):
    """Section 24: CAD_MESH_LIMIT ``structure_elements`` for a run with a structure on a mesh of more tetrahedra than
    STRUCTURE_LIMIT, a mesh kept from another run included; None otherwise. The mesh stays kept for heat and electric
    runs."""
    _, after = element_limits(kinds)
    if structured(kinds) and tetrahedra > after:
        return _refused("CAD_MESH_LIMIT", "The mesh has more tetrahedra than a run with a structure takes; it serves "
                        "heat and electric runs only.", reason="structure_elements", tetrahedra=int(tetrahedra),
                        limit=after)
    return None


def _meshed(prepared, jobs, fresh, estimate):
    """The mesh of ``mesh``, kept or made, or a refusal of the meshing."""
    solid, settings, doc = prepared["solid"], prepared["settings"], prepared["doc"]
    key, versions = mesh_key(prepared)
    metadata = dict(key=key, versions=versions, settings=settings, estimate=estimate)
    owner = "cad-mesh-" + key
    with _lock:
        # a mesh kept without its contact pairs does not serve a replay that has them (section 18.2.1): made again
        if key in _cache and not fresh and ("facet_pairs" not in solid["plc"]
                                            or "contact_pairs" in _cache[key]["volume_mesh"]):
            _cache.move_to_end(key)
            return dict(**_cache[key], reused=True, **metadata)
        if not jobs.claim_slot(owner):
            return _refused("CAD_MESH_BUSY", "A 3D computation is running. Try again when it finishes.")
    try:
        started = time.perf_counter()
        # Spawn with the same package search path even when running Studio directly from a checkout.
        # registered under the request's task, or held by its run (cad_replay.run_process), so that Stop and Cancel
        # end meshing too
        job = cad_replay.run_process([sys.executable, "-m", __spec__.name], timeout=180,
                                     input=json.dumps([solid, _size_inputs(doc), settings, key]).encode(),
                                     env={**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)})
        result = json.loads(job.stdout)
        if not result["ok"]:
            log = result.pop("log", None)
            if log:
                logging.getLogger(__name__).warning("CAD meshing %s: %s", result.get("params"), log)
            return after_meshing_counts(result, prepared, estimate)
        seconds = round(time.perf_counter() - started, 3)
        with _lock:
            _cache.pop(key, None)
            _cache[key] = result
            _seconds[key] = seconds
            if len(_cache) > mesh3d_jobs.MAX_KEPT:
                dropped, _ = _cache.popitem(last=False)
                _seconds.pop(dropped, None)
        return dict(**result, reused=False, **metadata)
    except subprocess.TimeoutExpired:
        return _refused("CAD_MESH_TIMEOUT", "CAD volume meshing timed out.")
    except cad_replay.Cancelled:
        return cad_replay.cancelled()
    except (ValueError, OSError, subprocess.CalledProcessError):
        return _refused("CAD_MESH", "The volume mesh worker did not finish.")
    finally:
        jobs.release_slot(owner)


def count(doc, h_mm=None, curve_tolerance_mm=None):
    """``POST /api/model3d/cad/count`` (cad_document_v16.md section 21.2): the count before meshing at these settings,
    with nothing meshed: ``{ok, estimate, limit, margin}`` and the keys of ``limit_counts``, the count over the limit
    included, or a refusal that comes before the count (the replay's, CAD_MESH_SIZE, CAD_MESH, a gap). ``margin`` is
    ``cad_limits.ESTIMATE_FACTOR``, the safety factor the screen multiplies the count by. A count over the limit adds ``size_to_try``'s keys when a larger size was counted within it at that margin.
    A count over ``structure_limit`` (section 24) adds ``suggested_structure_h_mm`` and ``suggested_structure_estimate``
    by the same rule and margin against that limit, in the time left of the same SEARCH_S, unless they would be the
    heat and electric runs' size (section 21.4). Where curved surfaces set the count, ``tolerance_to_try``'s keys are added
    for each limit the count at the margin is over, in the same time."""
    from . import cad_limits
    started = time.perf_counter()
    found = _count(doc, h_mm, curve_tolerance_mm)
    if not found.get("ok"):
        return found
    margin = cad_limits.ESTIMATE_FACTOR
    if found["estimate"] > found["limit"]:
        found.update(size_to_try(doc, found, curve_tolerance_mm, margin, started=started))
    structure_limit = found.get("structure_limit")
    if structure_limit is not None and found["estimate"] > structure_limit:
        structure = size_to_try(doc, found, curve_tolerance_mm, margin, started=started, limit=structure_limit)
        if structure and structure["suggested_h_mm"] != found.get("suggested_h_mm"):
            found.update(suggested_structure_h_mm=structure["suggested_h_mm"],
                         suggested_structure_estimate=structure["suggested_estimate"])
    tried = {}
    whole = tolerance_to_try(doc, found, margin, found["limit"], tried, started=started)
    found.update({f"suggested_{k}": v for k, v in whole.items()})
    if structure_limit is not None:
        part = tolerance_to_try(doc, found, margin, structure_limit, tried, started=started)
        if part != whole:
            found.update({f"suggested_structure_{k}": v for k, v in part.items()})
    return found


#: cad_document_v16.md section 21.4: the count route counts at most this many larger sizes for one to try, and each
#: after the first is this many times the one before it; no size is started once the request's counts have taken
#: SEARCH_S seconds (each count waits on a worker replay, 20 to 40 s on a part of a few hundred faces)
SIZE_TRIES = 3
SIZE_STEP = 1.25
SEARCH_S = 20.0
#: cad_document_v16.md section 21 (and 21.4): curved surfaces set a count that is at least FEATURE_BOUND times its volume term
#: and of which they hold at least CURVED_SHARE (the screen's FEATURE_BOUND and TOLERANCE_SHARE); a larger size then
#: changes little and the curve tolerance is the remedy, so no size is searched for
FEATURE_BOUND = 2
CURVED_SHARE = 0.2
#: section 21.4: a tolerance to try, for those counts. The count is first taken to fall as the tolerance to this power (21 public
#: parts have 0.27 to 1.11), then counted
TOLERANCE_POWER = 0.85


def _two_digits_up(h):
    """``h`` rounded up to two significant digits (a size a user can type)."""
    unit = 10.0 ** (math.floor(math.log10(h)) - 1)
    return float(f"{math.ceil(h / unit - 1e-9) * unit:.{max(0, -int(math.floor(math.log10(unit))))}f}")


def size_to_try(doc, found, curve_tolerance_mm, margin, started=None, clock=time.perf_counter, limit=None):
    """``{suggested_h_mm, suggested_estimate}`` for a count over its limit (cad_document_v16.md section 21.4), or {}:
    a larger target size, at the same curve tolerance, whose own count times ``margin`` is within the limit, with that
    count. The limit is ``found``'s, or ``limit`` (a structure run's, section 24), and each size's count is compared
    with the same one. The first size tried is the one at which the count, taken to go as 1 / h³ as its volume term does, would be
    the limit over ``margin``; each size is counted afresh, as the route counts it (the worker samples the surfaces
    at each size, and thin walls, mesh_size faces and curved surfaces do not go as 1 / h³), and each that does not fit
    is followed by one SIZE_STEP times larger, SIZE_TRIES sizes at most. None is searched for where curved surfaces
    set the count (section 21's rule: FEATURE_BOUND, CURVED_SHARE), and none is given where no size tried fits, or
    where the counts since ``started`` (the request's start, by ``clock``) have taken SEARCH_S seconds before the next
    size would start. A count that stopped at its limit (``whole`` false) is a lower bound, so the first size can be
    too small and the three sizes may not reach one that fits: the answer then has no size."""
    h, estimate = found["h_mm"], found["estimate"]
    if (found["tetrahedra"] >= FEATURE_BOUND * found["volume_tetrahedra"]
            and found.get("graded_share", 0.0) >= CURVED_SHARE):
        return {}
    limit = found["limit"] if limit is None else limit
    size = h * (estimate * margin / limit) ** (1 / 3)
    started = clock() if started is None else started
    for _ in range(SIZE_TRIES):
        if clock() - started > SEARCH_S:
            return {}
        size = _two_digits_up(max(size, h))
        counted = _count(doc, size, curve_tolerance_mm)
        if not counted.get("ok"):
            return {}
        if counted["estimate"] * margin <= limit:
            return dict(suggested_h_mm=size, suggested_estimate=counted["estimate"])
        size *= SIZE_STEP
    return {}


def tolerance_to_try(doc, found, margin, limit, tried, started=None, clock=time.perf_counter):
    """``{curve_tolerance_mm, tolerance_estimate}`` for a count that at ``margin`` is over ``limit`` where curved surfaces set
    it (section 21's rule), or {}: a larger curve tolerance at the same size (cad_document_v16.md section 21.4). At most
    SIZE_TRIES tolerances are counted afresh, up to the target size: the first where the count would meet the limit at the
    margin if it fell as t^TOLERANCE_POWER, the next by the same rule from the last count. A tolerance at which a face's
    sampled triangles are flatter than a run accepts (CAD_MESH_QUALITY ``angle``), or which is refused, is never named; the
    next is the geometric mean of it and the largest sound one. Named is the first whose count fits at the margin, else the
    largest sound one tried whose count is within the limit itself: its mesh may still exceed it. No
    tolerance is started once the counts since ``started`` have taken SEARCH_S. ``tried`` keeps the counts, by tolerance,
    for a second limit."""
    if (found["estimate"] * margin <= limit or found["tetrahedra"] < FEATURE_BOUND * found["volume_tetrahedra"]
            or found.get("graded_share", 0.0) < CURVED_SHARE):
        return {}
    own, size = found["curve_tolerance_mm"], found["h_mm"]
    started = clock() if started is None else started
    sound, flat, within = own, None, {}

    def falls_to(tolerance, estimate):
        return tolerance * (estimate * margin / limit) ** (1 / TOLERANCE_POWER)
    aim = falls_to(own, found["estimate"])
    for _ in range(SIZE_TRIES):
        tolerance = min(_two_digits_up(aim), size)
        if flat is not None and tolerance >= flat:
            tolerance = _two_digits_up(math.sqrt(sound * flat))
        if tolerance <= sound or (flat is not None and tolerance >= flat):
            break
        if tolerance not in tried:
            if clock() - started > SEARCH_S:
                break
            tried[tolerance] = _count_sound(doc, size, tolerance)
        estimate = tried[tolerance]
        if estimate is None:
            flat = tolerance
            continue
        if estimate <= limit:
            within = dict(curve_tolerance_mm=tolerance, tolerance_estimate=estimate)
            if estimate * margin <= limit:
                break
        sound, aim = tolerance, falls_to(tolerance, estimate)
    return within


def _count_sound(doc, h_mm, curve_tolerance_mm):
    """The count at these settings, or None where it is refused or a face's sampled triangles are flatter than a run takes."""
    prepared, refusal = prepare(doc, h_mm, curve_tolerance_mm)
    if refusal or _flat_lattice_angle(_plc_of(prepared)):
        return None
    counted = _count_prepared(prepared)
    return counted["estimate"] if counted.get("ok") else None


def _count(doc, h_mm, curve_tolerance_mm):
    """The count route's answer without a size or a tolerance to try."""
    prepared, refusal = prepare(doc, h_mm, curve_tolerance_mm)
    return refusal or _count_prepared(prepared)


def _count_prepared(prepared):
    from . import cad_limits
    estimate, refusal = limits_before_meshing(prepared)
    if refusal is not None:
        params = refusal.get("params") or {}
        if refusal.get("code") != "CAD_MESH_LIMIT" or params.get("reason") != "elements":
            return refusal
        found = {k: v for k, v in params.items() if k != "reason"}
        found.setdefault("estimate_limit", math.floor(element_limits()[0]))       # section 24: also when equal
    else:
        # the counts kept by limits_before_meshing, read once; counted again if other requests have pushed them out
        counted = _counted(_counts_key(prepared))
        if "estimate" not in counted:
            plc = _plc_of(prepared)
            counted = {}
            estimate_tetrahedra(plc, SizeField(prepared["doc"], plc, prepared["settings"]["h_mm"]), COUNT_STOP, counted)
        found = dict(estimate=math.ceil(estimate), limit=HEAT_ELECTRIC_LIMIT,
                     estimate_limit=math.floor(element_limits()[0]), **limit_counts(prepared, counted))
    # section 24: the limit of a run with a structure beside the heat and electric runs' limit
    return dict(ok=True, margin=cad_limits.ESTIMATE_FACTOR, structure_limit=STRUCTURE_LIMIT, **found)


def generate(doc, h_mm=None, curve_tolerance_mm=None, *, jobs):
    """The mesh route (cad_document_v6.md section 9): the shared checks, then CAD_MESH_LIMIT, the mesh
    and CAD_MESH_QUALITY."""
    prepared, refusal = prepare(doc, h_mm, curve_tolerance_mm)
    if refusal:
        return refusal
    built = mesh(prepared, jobs=jobs)
    if built["ok"]:
        # section 24: a mesh over STRUCTURE_LIMIT serves heat and electric runs only
        built["heat_electric_only"] = built["stats"]["tetrahedra"] > STRUCTURE_LIMIT
    return built


def _main(solid, sizes, settings, key):
    try:
        built = build(solid, sizes, settings)
    except Quality as exc:
        out = _refused("CAD_MESH_QUALITY", str(exc), **exc.params)
        return dict(out, log=exc.log) if exc.log else out
    except TooLarge:
        return _refused("CAD_MESH_LIMIT", "The tetrahedron count exceeds the Studio limit.")
    return dict(ok=True, **_pack_mesh(built, solid, key))


if __name__ == "__main__":
    try:
        payload = _main(*json.load(sys.stdin))
    except (ValueError, ArithmeticError) as exc:
        # any other failure while meshing a valid PLC is the adapter's or the mesher's, never the
        # model's: reason mesher, stage internal, its words for the log only (section 8)
        payload = dict(_refused("CAD_MESH_QUALITY", "The volume mesh fails its mesher check.", reason="mesher",
                                stage="internal"), log=f"{type(exc).__name__}: {exc}")
    print(json.dumps(payload, separators=(",", ":"), allow_nan=False))
