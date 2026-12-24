# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""General cylinders and spheres among prisms on the meshloom route (stage 5, slice 5; experimental).

A ``3d`` component with cylinders or spheres that no ``meshloom.builder`` configuration takes
(``geometry_builders3d``) is built here. The boxes and slab layers form the prism complex of
``geometry_engine3d`` (cut also at the cylinder ends); the cylinders and spheres are laid over it
under the contract's stage 5 compile conditions, every test exact on the pm integers:

- a cylinder's disk lies, in every slab it spans, strictly inside one owner-cell of the prisms (the
  last active prism, or the background) and strictly inside the domain; a cap lies inside one face
  or on none;
- two cylinders are disjoint, strictly nested, or the same disk stacked cap to cap;
- a sphere's bounding box meets no face; two spheres are disjoint or strictly nested.

Later wins: a point inside disks and spheres belongs to the last of the features that contain it.
The exact complex (``CurvedComplex3D``) keeps the circles, cylinder sides and spheres exact; the
mesh samples them with meshloom's public samplers (``builder.cylinder_side``, ``builder.sphere_patch``)
at the smaller region size on the two sides, and each sampled surface is reported as
``I-SURFACE-SAMPLED``. Two cases the contract allows are not taken yet in this slice and are refused
by name: a prism wholly inside a cylinder's disk, and a disk or sphere across the joint of two prisms
of one region.
"""

from __future__ import annotations

import bisect
import math
from dataclasses import dataclass, field
from fractions import Fraction

from .geometry_document import GeometryError, MESHER_RELATIVE_TOLERANCE, small_feature_error
from . import geometry_engine3d as E
from .geometry_builders3d import CURVED, CODE

PM_PER_M = 10 ** 12


def _path(comp, i: int) -> str:
    return f"geometry.components.{comp.name}.features[{i}]"


def _refuse(message: str, path: str, code: str = CODE):
    raise GeometryError(message, path=path, code=code)


def _num(k, comp) -> str:
    v = Fraction(k) / comp.pm_per_unit
    return str(v.numerator) if v.denominator == 1 else f"{float(v):g}"


def _m(k) -> float:
    return float(Fraction(k, PM_PER_M))


# ----------------------------------------------------------------------------- owners and features

@dataclass(frozen=True)
class Owner:
    """Who a volume belongs to: a prism, a cylinder or sphere, or the background."""

    index: int                      # feature index; -1 for the background
    key: str                        # a prism's provenance prefix, a curved feature's id, "background"
    region: str
    material: object
    size: int | None                # pm

    @property
    def void(self) -> bool:
        return self.material is None


def _joined(a, b) -> bool:
    """Two sides with no face between them: both void or outside, or one region."""
    va = a is None or a.void
    vb = b is None or b.void
    if va and vb:
        return True
    return not va and not vb and a.region == b.region


def _later(*owners) -> Owner:
    return max(owners, key=lambda o: o.index)


@dataclass
class _Cyl:
    i: int
    f: object
    cx: int
    cy: int
    r: int
    z0: int                         # clipped to the domain
    z1: int
    owner: Owner
    column: int = -1
    slabs: range = range(0)

    def contains(self, other) -> bool:
        """Its disk contains ``other``'s (equal disks included)."""
        d2 = (self.cx - other.cx) ** 2 + (self.cy - other.cy) ** 2
        if d2 == 0 and self.r == other.r:
            return True
        return other.r < self.r and d2 < (self.r - other.r) ** 2


@dataclass
class _Sph:
    i: int
    f: object
    c: tuple
    r: int
    owner: Owner

    def contains(self, other) -> bool:
        # the radii first: most pairs end there, and a component of many spheres asks for every pair more than once
        if not other.r < self.r:
            return False
        (ax, ay, az), (bx, by, bz) = self.c, other.c
        return (ax - bx) ** 2 + (ay - by) ** 2 + (az - bz) ** 2 < (self.r - other.r) ** 2


def _segment_vs_circle(cx, cy, r, a, b):
    """``"out"`` (no common point), ``"in"`` (strictly inside the open disk), ``"touch"`` (tangent) or
    ``"cross"``, for an axis-aligned segment a-b (pm)."""
    (ax, ay), (bx, by) = a, b
    px = min(max(cx, min(ax, bx)), max(ax, bx))
    py = min(max(cy, min(ay, by)), max(ay, by))
    near = (px - cx) ** 2 + (py - cy) ** 2
    far = max((ax - cx) ** 2 + (ay - cy) ** 2, (bx - cx) ** 2 + (by - cy) ** 2)
    r2 = r * r
    if near > r2:
        return "out"
    if far < r2:
        return "in"
    return "touch" if near == r2 else "cross"


def _rect_dist2(px, py, x0, x1, y0, y1):
    dx = max(x0 - px, 0, px - x1)
    dy = max(y0 - py, 0, py - y1)
    return dx * dx + dy * dy


class _Analysis:
    """The prism complex with the cylinders and spheres laid over it: the checks, owners and atoms."""

    def __init__(self, comp, opts):
        self.comp, self.opts = comp, opts
        d = comp.domain
        self.dom = (d["xmin"], d["xmax"], d["ymin"], d["ymax"], d["zmin"], d["zmax"])
        bg = comp.background.get("material", E._MISSING)
        self.bg = Owner(-1, "background", "background", bg, comp.background.get("mesh_size"))

    # -- building ------------------------------------------------------------------------------

    def run(self):
        comp = self.comp
        self._refuse_options()
        self.P = E._prisms(comp, lone_layers=False, skip=CURVED)
        for p in self.P:
            if p.kind == "footprint":
                _refuse(f"layers {comp.features[p.feature_index].name!r} has footprint layers; beside a cylinder or "
                        "sphere that meshloom's builder shapes do not cover, a 3d component takes only boxes, slab "
                        "layers and rect extrudes", _path(comp, p.feature_index))
            if p.kind == "extrude" and p.profile[0] != "rect":
                _refuse(f"extrude {comp.features[p.feature_index].name!r} has a {p.profile[0]} profile; beside a "
                        "cylinder or sphere that meshloom's builder shapes do not cover, a 3d component takes only "
                        "boxes, slab layers and rect extrudes", _path(comp, p.feature_index))
        self._curved_features()
        self._check_regions()
        extra = sorted({z for c in self.cyls for z in (c.z0, c.z1)})
        self.cx0 = E._prism_build(comp, self.P, extra)
        cx0 = self.cx0
        self.L = cx0.levels
        self.nslab = len(self.L) - 1
        self.rc = cx0._plan
        self.V = [(int(x.a), int(y.a)) for x, y in self.rc.vertices]
        self.xs, self.ys = E._grid_lines(cx0)
        self.grid = E._grid_cells(cx0, self.xs, self.ys)
        self.at = {(c.fine, c.slab): c for c in cx0.cells}
        self.cell_owner = {c.index: Owner(c.feature_index, c.provenance, c.region, c.material, c.mesh_size)
                           for c in cx0.cells}
        for c in self.cyls:
            c.slabs = range(self.L.index(c.z0), self.L.index(c.z1))
        self._disk_cache = {}
        self.k_in = {}                                  # (cylinder i, slab) -> host owner over the disk
        for c in self.cyls:
            self._check_cylinder(c)
        self._check_cylinder_pairs()
        self._columns()
        self.host_sph = {}
        for s in self.sphs:
            self._check_sphere(s)
        return self

    def _refuse_options(self):
        comp, opts = self.comp, self.opts
        if opts.get("gradings"):
            from .geometry_builders3d import _refuse_grading
            _refuse_grading(opts)
        if opts["controls"]:
            where = opts["controls"][0]["path"]
            _refuse(f"{where}: a 3d component with a sampled surface takes element sizes on features and the "
                    "background only, until a later slice", where)
        from .geometry_builders3d import takes_selections
        if not takes_selections(comp) and (comp.selections or comp.boundary_tags):
            what = "selections" if comp.selections else "boundary_tags"
            where = f"geometry.components.{comp.name}.{what}"
            _refuse(f"{where}: {what} are not taken yet with a sampled surface", where)

    def _curved_features(self):
        comp = self.comp
        x0, x1, y0, y1, zlo, zhi = self.dom
        self.cyls, self.sphs = [], []
        for i, f in enumerate(comp.features):
            if f.type not in CURVED:
                continue
            d = f.data
            owner = Owner(i, f.id, f.region, f.material, f.mesh_size)
            if f.type == "cylinder":
                if d.get("axis", "z") != "z":
                    _refuse(f"cylinder {f.name!r} has axis {d['axis']!r}; stage 5 takes z cylinders only",
                            _path(comp, i))
                z0, z1 = max(d["zmin"], zlo), min(d["zmax"], zhi)
                cx, cy, r = d["cx"], d["cy"], d["r"]
                outside = cx + r <= x0 or cx - r >= x1 or cy + r <= y0 or cy - r >= y1
                if z0 >= z1 or outside:
                    continue                            # clipped away: no part inside the domain
                self.cyls.append(_Cyl(i, f, cx, cy, r, z0, z1, owner))
            else:
                self.sphs.append(_Sph(i, f, (d["cx"], d["cy"], d["cz"]), d["r"], owner))

    def _check_regions(self):
        """One material per region across the prisms, the background and the curved features (the
        prisms among themselves are checked by ``geometry_engine3d._prisms``)."""
        comp = self.comp
        seen = {"background": (self.bg.material, "background")}
        for p in self.P:
            seen.setdefault(p.region, (p.material, p.prefix))
        for c in [*self.cyls, *self.sphs]:
            f = c.f
            path = _path(comp, c.i)
            if f.region == "background":
                _refuse(f"{path}: {f.type} {f.name!r} takes the region name 'background', which is reserved", path,
                        "E-CONTRACT")
            first = seen.setdefault(f.region, (f.material, f.id))
            if first[0] != f.material:
                _refuse(f"{path}: region {f.region!r} merges {first[1]!r} and {f.id!r}, whose materials differ", path,
                        "E-CONTRACT")

    # -- point location in the prism complex ----------------------------------------------------

    def _rects_meeting_disk(self, cx, cy, r):
        key = (cx, cy, r)
        out = self._disk_cache.get(key)
        if out is None:
            xs, ys, r2 = self.xs, self.ys, r * r
            out = set()
            i0 = max(0, bisect.bisect_left(xs, cx - r) - 1)
            i1 = min(len(xs) - 1, bisect.bisect_right(xs, cx + r))
            j0 = max(0, bisect.bisect_left(ys, cy - r) - 1)
            j1 = min(len(ys) - 1, bisect.bisect_right(ys, cy + r))
            for i in range(i0, i1):
                for j in range(j0, j1):
                    if _rect_dist2(cx, cy, xs[i], xs[i + 1], ys[j], ys[j + 1]) < r2:
                        out.add(self.grid[i][j])
            out.discard(None)
            self._disk_cache[key] = out
        return out

    def _rects_meeting_box(self, x0, x1, y0, y1):
        xs, ys = self.xs, self.ys
        out = set()
        for i in range(len(xs) - 1):
            if not (xs[i] < x1 and xs[i + 1] > x0):
                continue
            for j in range(len(ys) - 1):
                if ys[j] < y1 and ys[j + 1] > y0:
                    out.add(self.grid[i][j])
        out.discard(None)
        return out

    def owner(self, fine, s) -> Owner:
        return self.cell_owner[self.at[(fine, s)].index]

    def _owners(self, fines, s) -> dict:
        out = {}
        for ci in fines:
            o = self.owner(ci, s)
            out.setdefault(o.key, o)
        return out

    def _hprov(self, fine, z) -> frozenset:
        """The horizontal provenance of a fine cell at level z (``_Builder._horizontal``'s rule)."""
        out = set()
        if z == self.dom[4]:
            out.add("domain.z0")
        if z == self.dom[5]:
            out.add("domain.z1")
        for k in self.rc.cells[fine].membership:
            if k < 0:
                continue
            b = self.P[k].bounds
            if b[4] == z:
                out.add(self.P[k].part("z0"))
            if b[5] == z:
                out.add(self.P[k].part("z1"))
        return frozenset(out)

    def _active(self, k, s) -> bool:
        b = self.P[k].bounds
        return b[4] <= self.L[s] and b[5] >= self.L[s + 1]

    def _curve_part(self, curve, s):
        """(prism index, part name) of the latest prism active in slab s whose side holds the curve."""
        best = None
        for name in curve.provenance:
            fid, part = name.split(".", 1)
            if fid == "domain":
                continue
            k = int(fid[1:])
            if s is not None and not self._active(k, s):
                continue
            if best is None or self.P[k].feature_index > self.P[best[0]].feature_index:
                sides = E._PROFILE_PARTS["rect"] if self.P[k].kind == "extrude" else E._RECT_PART
                best = (k, self.P[k].part(sides[part]))
        return best

    # -- cylinders --------------------------------------------------------------------------------

    def _disk_owner(self, c, s, *, cap=None):
        """The host owner over cylinder c's disk in slab s, which must be one; otherwise the refusal
        that names why (a side crossed or touched, a prism inside the disk, a joint of one region; with
        ``cap`` "bottom" or "top", the cap stem)."""
        fines = self._rects_meeting_disk(c.cx, c.cy, c.r)
        owners = self._owners(fines, s)
        comp, f = self.comp, c.f
        found = {}
        for k in self.rc.curves:                        # a side tangent to the circle leaves the owner uniform
            if k.left is None or k.right is None:
                continue
            ol, orr = self.owner(k.left, s), self.owner(k.right, s)
            if ol.key == orr.key:
                continue
            how = _segment_vs_circle(c.cx, c.cy, c.r, self.V[k.a], self.V[k.b])
            if how != "out":
                found.setdefault(how, (k, ol, orr))
        if len(owners) == 1 and not found:
            return next(iter(owners.values()))
        for how in ("cross", "touch", "in"):
            if how not in found:
                continue
            k, ol, orr = found[how]
            part = self._curve_part(k, s)
            pk, pname = part if part is not None else (None, "domain")
            prism = self.P[pk] if pk is not None else None
            later = max(c.i, prism.feature_index if prism else -1)
            if cap is not None:
                z = c.z0 if cap == "bottom" else c.z1
                if prism is not None and prism.bounds[5] == z:
                    pname = prism.part("z1")
                elif prism is not None and prism.bounds[4] == z:
                    pname = prism.part("z0")
                _refuse(f"cap {f.id}.{cap} lies partly on {pname}; a cap lies inside one face or on none",
                        _path(comp, later))
            if how == "in":
                feat = comp.features[prism.feature_index]
                _refuse(f"{feat.type} {feat.name!r} lies inside cylinder {f.name!r}'s disk; a prism inside a "
                        "cylinder is not taken yet", _path(comp, later))
            if not ol.void and not orr.void and ol.region == orr.region:
                a, b = sorted((ol.key, orr.key))
                _refuse(f"cylinder {f.name!r} lies across the joint of {a!r} and {b!r}, which share the region "
                        f"{ol.region!r}; a cylinder across two prisms of one region is not taken yet",
                        _path(comp, later))
            if how == "touch":
                _refuse(f"cylinder {f.name!r} touches {pname} at one line; move it inside or away", _path(comp, later))
            za, zb = max(c.z0, prism.bounds[4]), min(c.z1, prism.bounds[5])
            _refuse(f"cylinder {f.name!r} crosses the side {pname} between z = {_num(za, comp)} and "
                    f"{_num(zb, comp)} {comp.length_unit}; a cylinder must lie inside or outside every side it spans",
                    _path(comp, later))
        _refuse(f"cylinder {f.name!r} lies on more than one owner-cell in a slab; not taken yet", _path(comp, c.i))

    def _check_cylinder(self, c):
        for s in c.slabs:
            self.k_in[(c.i, s)] = self._disk_owner(c, s)
        lo, hi = c.slabs.start, c.slabs.stop
        if lo > 0:
            self.k_in[(c.i, lo - 1)] = self._disk_owner(c, lo - 1, cap="bottom")
        if hi < self.nslab:
            self.k_in[(c.i, hi)] = self._disk_owner(c, hi, cap="top")
        # one horizontal provenance over the disk wherever a face can lie inside it: the caps, and the
        # levels where the host's region changes
        levels = {c.z0, c.z1}
        for s in range(lo + 1, hi):
            if not _joined(self.k_in[(c.i, s - 1)], self.k_in[(c.i, s)]):
                levels.add(self.L[s])
        fines = sorted(self._rects_meeting_disk(c.cx, c.cy, c.r))
        for z in sorted(levels):
            provs = {self._hprov(ci, z) for ci in fines}
            if len(provs) > 1:
                parts = sorted(set.union(*map(set, provs)) - set.intersection(*map(set, provs)))
                fid = parts[0].split(".", 1)[0]
                later = max(c.i, next((k for k, g in enumerate(self.comp.features) if g.id == fid), -1))
                cap = "bottom" if z == c.z0 else "top" if z == c.z1 else "side"
                where = f"{c.f.id}.{cap}" if cap != "side" else f"{c.f.id} at z = {_num(z, self.comp)}"
                _refuse(f"cap {where} lies partly on {parts[0]}; a cap lies inside one face or on none",
                        _path(self.comp, later))

    def _check_cylinder_pairs(self):
        comp = self.comp
        cyls = self.cyls
        for b_ in range(len(cyls)):
            for a_ in range(b_):
                a, b = cyls[a_], cyls[b_]
                d2 = (a.cx - b.cx) ** 2 + (a.cy - b.cy) ** 2
                equal = d2 == 0 and a.r == b.r
                disjoint = d2 > (a.r + b.r) ** 2
                nested = a.r != b.r and d2 < (a.r - b.r) ** 2
                zlo, zhi = max(a.z0, b.z0), min(a.z1, b.z1)
                if zlo < zhi:
                    if not (disjoint or nested):
                        _refuse(f"cylinders {a.f.name!r} and {b.f.name!r} cross between z = {_num(zlo, comp)} and "
                                f"{_num(zhi, comp)} {comp.length_unit}; they must be disjoint, nested or stacked cap "
                                "to cap", _path(comp, b.i))
                elif zlo == zhi and not (equal or disjoint or nested):
                    lower, upper = (a, b) if a.z1 == zlo else (b, a)
                    if b is upper:
                        msg = f"cap {upper.f.id}.bottom lies partly on {lower.f.id}.top"
                    else:
                        msg = f"cap {lower.f.id}.top lies partly on {upper.f.id}.bottom"
                    _refuse(f"{msg}; a cap lies inside one face or on none", _path(comp, b.i))

    def _columns(self):
        """Equal disks stacked cap to cap form one column, sampled as one side."""
        cols: list = []
        for c in sorted(self.cyls, key=lambda c: (c.cx, c.cy, c.r, c.z0)):
            last = cols[-1][-1] if cols else None
            if last is not None and (last.cx, last.cy, last.r, last.z1) == (c.cx, c.cy, c.r, c.z0):
                cols[-1].append(c)
            else:
                cols.append([c])
        self.columns = cols
        for k, col in enumerate(cols):
            for c in col:
                c.column = k

    def cyl_in(self, column, s):
        """The cylinder of a column active in slab s, or None."""
        for c in self.columns[column]:
            if s in c.slabs:
                return c
        return None

    def active(self, s):
        return [c for c in self.cyls if s in c.slabs]

    def host(self, c, s) -> Owner:
        """The prism owner over cylinder c's disk in slab s (checked uniform where c can be seen)."""
        o = self.k_in.get((c.i, s))
        if o is None:
            owners = self._owners(self._rects_meeting_disk(c.cx, c.cy, c.r), s)
            o = _later(*owners.values())
            self.k_in[(c.i, s)] = o
        return o

    def disk_owner(self, c, s) -> Owner:
        """The owner of the part of c's disk in slab s outside the disks nested in it: the last of the
        host and every active cylinder containing the disk."""
        return _later(self.host(c, s), *[e.owner for e in self.active(s) if e.contains(c)])

    def disk_parent(self, c, s):
        """The innermost active cylinder in slab s strictly containing c's disk, or None (the host)."""
        best = None
        for e in self.active(s):
            if e is not c and e.contains(c) and not c.contains(e):
                if best is None or best.contains(e):
                    best = e
        return best

    def outside_owner(self, c, s) -> Owner:
        p = self.disk_parent(c, s)
        return self.disk_owner(p, s) if p is not None else self.host(c, s)

    def disk_children(self, c, s, among=None):
        """The disks directly inside c's in slab s (or among the given cylinders)."""
        inner = [e for e in (among if among is not None else self.active(s))
                 if e is not c and c.contains(e) and not e.contains(c)]
        return [e for e in inner if not any(g is not e and g.contains(e) and not e.contains(g) for g in inner)]

    # -- spheres ----------------------------------------------------------------------------------

    def _check_sphere(self, sp):
        comp, f = self.comp, sp.f
        (cx, cy, cz), r = sp.c, sp.r
        box = (cx - r, cx + r, cy - r, cy + r, cz - r, cz + r)
        r2 = r * r
        for face in self.cx0.faces:
            if not _face_meets_box(face, box):
                continue
            names = sorted(face.provenance)
            fids = {n.split(".", 1)[0] for n in names}
            idx = {g.id: k for k, g in enumerate(comp.features)}
            later_f = max((idx[i] for i in fids if i in idx), default=-1)
            path = _path(comp, max(sp.i, later_f))
            pts = [p for lp in face.loops for p in lp]
            if all(sum((p[a] - sp.c[a]) ** 2 for a in range(3)) < r2 for p in pts) and later_f >= 0:
                _refuse(f"sphere {f.name!r} contains {comp.features[later_f].name!r}; stage 5 takes spheres inside "
                        "one region only", path)
            name = next((n for n in names if n.split(".", 1)[0] == (comp.features[later_f].id if later_f >= 0
                                                                     else "domain")), names[0])
            _refuse(f"sphere {f.name!r} touches or crosses {name}; a sphere lies strictly inside one region", path)
        for c in self.cyls:
            near2 = _rect_dist2(c.cx, c.cy, box[0], box[1], box[2], box[3])
            far2 = max((x - c.cx) ** 2 + (y - c.cy) ** 2 for x in box[:2] for y in box[2:4])
            meets = c.z0 <= box[5] and box[4] <= c.z1 and near2 <= c.r ** 2
            inside = c.z0 < box[4] and box[5] < c.z1 and far2 < c.r ** 2
            if meets and not inside:
                path = _path(comp, max(sp.i, c.i))
                rho2 = (cx - c.cx) ** 2 + (cy - c.cy) ** 2
                dz = max(abs(c.z0 - cz), abs(c.z1 - cz))
                if (math.isqrt(rho2) + 1 + c.r) ** 2 + dz * dz < r2:
                    _refuse(f"sphere {f.name!r} contains {c.f.name!r}; stage 5 takes spheres inside one region only",
                            path)
                part = "side" if box[4] < c.z1 and c.z0 < box[5] and near2 <= c.r ** 2 <= far2 else \
                    ("bottom" if box[4] <= c.z0 <= box[5] else "top")
                _refuse(f"sphere {f.name!r} touches or crosses {c.f.id}.{part}; a sphere lies strictly inside one "
                        "region", path)
        fines = self._rects_meeting_box(*box[:4])
        slabs = [s for s in range(self.nslab) if self.L[s] < box[5] and self.L[s + 1] > box[4]]
        owners = {}
        for s in slabs:
            owners.update(self._owners(fines, s))
        if len(owners) > 1:
            a, b = sorted(owners)[:2]
            later_f = max(o.index for o in owners.values())
            _refuse(f"sphere {f.name!r} lies across the joint of {a!r} and {b!r}, which share the region "
                    f"{owners[a].region!r}; a sphere across two prisms of one region is not taken yet",
                    _path(comp, max(sp.i, later_f)))
        s_mid = next(s for s in slabs if self.L[s] <= cz < self.L[s + 1]) if cz < self.L[-1] else slabs[-1]
        self.host_sph[sp.i] = (next(iter(owners.values())), s_mid,
                               [c for c in self.cyls if s_mid in c.slabs
                                and (cx - c.cx) ** 2 + (cy - c.cy) ** 2 < c.r ** 2])

    def sphere_owner(self, sp) -> Owner:
        host, s, cyls = self.host_sph[sp.i]
        return _later(host, *[c.owner for c in cyls], *[t.owner for t in self.sphs if t.contains(sp) or t is sp])

    def sphere_parent(self, sp):
        best = None
        for t in self.sphs:
            if t is not sp and t.contains(sp) and (best is None or best.contains(t)):
                best = t
        return best

    def sphere_outside(self, sp) -> Owner:
        p = self.sphere_parent(sp)
        if p is not None:
            return self.sphere_owner(p)
        host, s, cyls = self.host_sph[sp.i]
        return _later(host, *[c.owner for c in cyls])


def _face_meets_box(face, box) -> bool:
    """A planar face of the prism complex meets the closed box (exact)."""
    a = face.axis
    if not box[2 * a] <= face.coord <= box[2 * a + 1]:
        return False
    u, v = [b for b in range(3) if b != a]
    rx0, rx1, ry0, ry1 = box[2 * u], box[2 * u + 1], box[2 * v], box[2 * v + 1]
    loops = [[(p[u], p[v]) for p in lp] for lp in face.loops]
    for lp in loops:
        n = len(lp)
        for i in range(n):
            (x0, y0), (x1, y1) = lp[i], lp[(i + 1) % n]
            if min(x0, x1) <= rx1 and max(x0, x1) >= rx0 and min(y0, y1) <= ry1 and max(y0, y1) >= ry0:
                return True
    mx, my = Fraction(rx0 + rx1, 2), Fraction(ry0 + ry1, 2)
    return E._inside_loops(mx, my, loops)


# ----------------------------------------------------------------------------- the exact complex

def _side_key(o):
    return ("void",) if (o is None or o.void) else ("region", o.region)


@dataclass
class CurvedFace:
    """A face of the curved complex: planar (``plane``, axis-aligned, its loops pm points or exact circles),
    a piece of a cylinder side (``cylinder``) or a sphere (``sphere``)."""

    index: int
    kind: str                       # "plane", "cylinder" or "sphere"
    provenance: frozenset
    minus: object                   # Owner or None; a curved face's minus side is its outside
    plus: object
    exterior: bool
    area: tuple                     # pm^2, exact: (a, b) for a + b pi
    axis: int | None = None         # plane: coordinate[axis] == coord
    coord: int | None = None
    loops: list = field(default_factory=list)    # plane: [outer, hole, ...]: pm point lists or ("circle", col, z)
    holes: list = field(default_factory=list)    # plane faces of the prism complex: circles cut out (col, z)
    base: int | None = None         # the prism complex's face it comes from
    column: int | None = None       # cylinder: its column, cylinder feature index and z range (pm)
    feature: int | None = None
    z: tuple | None = None
    tag: str | None = None
    sphere: int | None = None
    cell_sides: tuple = (frozenset(), frozenset())     # the region cells on the minus and plus sides

    @property
    def sides(self):
        """(minus, plus) as sets of ``CurvedComplex3D.cells`` indices (empty: outside the domain), the
        interface of the prism complex's faces."""
        return self.cell_sides

    @property
    def minus_region(self):
        return None if self.minus is None or self.minus.void else self.minus.region

    @property
    def plus_region(self):
        return None if self.plus is None or self.plus.void else self.plus.region


@dataclass(frozen=True)
class RegionCell:
    """One region of a curved complex, as a cell (``CurvedComplex3D.cells``): the faces' ``sides`` name these."""

    index: int
    region: str
    material: object
    feature_index: int              # the region's first owner in feature order; -1 the background

    @property
    def void(self) -> bool:
        return self.material is None


@dataclass
class CurvedComplex3D:
    """The exact 3D complex of a component with general cylinders and spheres (slice 5): the prism complex
    ``base`` with the disks cut from its faces, the cylinder side pieces, the disk and annulus faces and the
    spheres. Region volumes are exact, a + b pi in pm^3."""

    component: str
    domain: dict
    levels: list
    faces: list
    volumes: dict                   # region -> (a, b): a + b pi pm^3
    base: object = field(repr=False, default=None)
    analysis: object = field(repr=False, default=None)
    cells: list = field(default_factory=list)          # RegionCell per region
    feature_volumes: dict = field(default_factory=dict)  # feature index (-1 background) -> (a, b): a + b pi pm^3
    curved = True

    def region_names(self) -> list:
        """The non-void regions in feature order, the background last (as the prism complex orders them)."""
        order = sorted((c for c in self.cells if not c.void),
                       key=lambda c: (len(self.cells) + 1 if c.feature_index < 0 else c.feature_index, c.index))
        return [c.region for c in order]

    def volume_of_region(self, region: str) -> tuple:
        """Exact (a, b) with the volume a + b pi pm^3."""
        return self.volumes[region]

    def volume_m3(self, region: str) -> float:
        a, b = self.volumes[region]
        return float(a / 10 ** 36) + float(b / 10 ** 36) * math.pi

    def faces_with(self, provenance: str) -> list:
        return [f.index for f in self.faces if provenance in f.provenance]

    def exterior_faces(self) -> list:
        return [f.index for f in self.faces if f.exterior]


def _tag(prov, exterior):
    if not exterior:
        return None
    sides = {f"domain.{t}": t for t in E.SIDE_TAGS}
    return next((sides[n] for n in sorted(prov) if n in sides), E.VOID_TAG)


def _build_complex(A: _Analysis) -> CurvedComplex3D:
    cx0, L, comp = A.cx0, A.L, A.comp
    faces: list = []

    def side_owner(cells):
        if not cells:
            return None
        return A.cell_owner[min(cells)]

    for f in cx0.faces:
        if not E._meshed(cx0, f):
            continue
        faces.append(CurvedFace(len(faces), "plane", f.provenance, side_owner(f.minus), side_owner(f.plus),
                                f.exterior, (Fraction(f.area), Fraction(0)), axis=f.axis, coord=f.coord,
                                loops=f.loops, base=f.index, tag=f.tag))
    base_face = {fc.base: fc for fc in faces}

    # side pieces, per column
    pieces = []                                         # (column, s0, s1, cylinder, outside, inside)
    for k, col in enumerate(A.columns):
        run = None
        for s in range(A.nslab):
            c = A.cyl_in(k, s)
            if c is None:
                run = None
                continue
            inside, outside = A.disk_owner(c, s), A.outside_owner(c, s)
            if _joined(inside, outside):
                run = None
                continue
            key = (_side_key(outside), _side_key(inside), c.i)
            if run is not None and run[0] == key and run[1][2] == s - 1:
                run[1][2] = s
            else:
                run = (key, [k, s, s, c, outside, inside])
                pieces.append(run[1])
    A.pieces = [tuple(p) for p in pieces]
    rings = {}                                          # column -> ring levels (pm)
    for k, s0, s1, c, outside, inside in A.pieces:
        rings.setdefault(k, set()).update({L[s0], L[s1 + 1]})
    A.ring_levels = rings
    for k, s0, s1, c, outside, inside in A.pieces:
        ext = outside.void or inside.void
        prov = frozenset({f"{c.f.id}.side"})
        faces.append(CurvedFace(len(faces), "cylinder", prov, outside, inside, ext,
                                (Fraction(0), Fraction(2 * c.r * (L[s1 + 1] - L[s0]))), column=k, feature=c.i,
                                z=(L[s0], L[s1 + 1]), tag=_tag(prov, ext)))

    # planar faces inside the disks, level by level
    for l, z in enumerate(L):
        nodes = [k for k, lv in rings.items() if z in lv]
        if not nodes:
            continue
        rep = {k: A.columns[k][0] for k in nodes}       # the disk of a column (equal along it)

        def inside_of(a, b):                            # disk of column a strictly inside column b's
            return a != b and rep[b].contains(rep[a]) and not rep[a].contains(rep[b])

        parent = {}
        for a in nodes:
            outer = [b for b in nodes if inside_of(a, b)]
            parent[a] = min(outer, key=lambda b: rep[b].r) if outer else None
        children = {a: [b for b in nodes if parent[b] == a] for a in nodes}
        for a in nodes:
            d = rep[a]
            below, above = _piece_owner(A, a, l - 1), _piece_owner(A, a, l)
            if parent[a] is None:
                _cut_hole(A, faces, base_face, a, z)
            if _joined(below, above):
                continue
            fine = _fine_at(A, d.cx, d.cy)
            prov = set(A._hprov(fine, z))
            chain, b = [], a
            while b is not None:
                chain.append(b)
                b = parent[b]
            for b in chain:
                for c in A.columns[b]:
                    if c.z0 == z:
                        prov.add(f"{c.f.id}.bottom")
                    if c.z1 == z:
                        prov.add(f"{c.f.id}.top")
            prov = frozenset(prov)
            ext = below is None or below.void or above is None or above.void
            loops = [("circle", a, z)] + [("circle", ch, z) for ch in children[a]]
            area = (Fraction(0), Fraction(d.r * d.r - sum(rep[ch].r ** 2 for ch in children[a])))
            faces.append(CurvedFace(len(faces), "plane", prov, below, above, ext, area, axis=2, coord=z, loops=loops,
                                    tag=_tag(prov, ext)))

    for sp in A.sphs:
        inside, outside = A.sphere_owner(sp), A.sphere_outside(sp)
        if _joined(inside, outside):
            continue
        ext = inside.void or outside.void
        prov = frozenset({f"{sp.f.id}.surface"})
        faces.append(CurvedFace(len(faces), "sphere", prov, outside, inside, ext,
                                (Fraction(0), Fraction(4 * sp.r * sp.r)), sphere=sp.i, tag=_tag(prov, ext)))

    volumes, by_feature = _volumes(A)
    cx = CurvedComplex3D(comp.name, dict(comp.domain), list(L), faces, volumes, cx0, A,
                         feature_volumes=by_feature)
    cx._meshed = {o.region for f in faces for o in (f.minus, f.plus) if o is not None and not o.void} | \
        {c.region for c in cx0.cells if not c.void}
    owners: dict = {}
    for o in [A.cell_owner[c.index] for c in cx0.cells] + [o for f in faces for o in (f.minus, f.plus) if o]:
        first = owners.get(o.region)
        if first is None or (o.index >= 0 and (first.index < 0 or o.index < first.index)):
            owners[o.region] = o
    cell_of = {}
    for region, o in owners.items():
        cell_of[region] = len(cx.cells)
        cx.cells.append(RegionCell(len(cx.cells), region, o.material, o.index))
    for f in faces:
        f.cell_sides = tuple(frozenset({cell_of[o.region]}) if o is not None else frozenset() for o in (f.minus, f.plus))
    return cx


def _fine_at(A, x, y):
    i = min(max(bisect.bisect_right(A.xs, x) - 1, 0), len(A.xs) - 2)
    j = min(max(bisect.bisect_right(A.ys, y) - 1, 0), len(A.ys) - 2)
    return A.grid[i][j]


def _piece_owner(A, k, s):
    """The owner in slab s of the part of column k's disk outside the disks nested in it."""
    if s < 0 or s >= A.nslab:
        return None
    c = A.cyl_in(k, s)
    if c is not None:
        return A.disk_owner(c, s)
    d = A.columns[k][0]
    outer = [e for e in A.active(s) if e.contains(d)]
    if outer:
        return A.disk_owner(min(outer, key=lambda e: e.r), s)
    near = next(c for c in A.columns[k] if s in (c.slabs.start - 1, c.slabs.stop))
    return A.host(near, s)


def _cut_hole(A, faces, base_face, k, z):
    """Cut column k's disk out of the prism complex's horizontal face at z that holds it, if any."""
    d = A.columns[k][0]
    for fc in base_face.values():
        if fc.axis != 2 or fc.coord != z:
            continue
        loops = [[(p[0], p[1]) for p in lp] for lp in fc.loops]
        if not E._inside_loops(d.cx, d.cy, loops):
            continue
        for lp in loops:
            for i in range(len(lp)):
                if _segment_vs_circle(d.cx, d.cy, d.r, lp[i], lp[(i + 1) % len(lp)]) != "out":
                    _refuse(f"cylinder {d.f.name!r}: its disk at z = {_num(z, A.comp)} {A.comp.length_unit} lies on "
                            f"two pieces of the face {sorted(fc.provenance)[0]}; not taken yet", _path(A.comp, d.i))
        fc.holes.append((k, z))
        a, b = fc.area
        fc.area = (a, b - d.r * d.r)
        return


def _volumes(A) -> tuple:
    """Exact volumes, a + b pi pm^3, as ``(by region, by owner feature index)`` (-1 the background): the
    prism complex's cells, less the disks and spheres they hold, plus each disk piece and sphere shell."""
    vol: dict = {}
    by_feature: dict = {}

    def add(owner, a=0, b=0):
        for table, key in ((vol, owner.region), (by_feature, owner.index)):
            v = table.setdefault(key, [Fraction(0), Fraction(0)])
            v[0] += a
            v[1] += b

    for c in A.cx0.cells:
        add(A.cell_owner[c.index], c.volume)
    for s in range(A.nslab):
        dz = A.L[s + 1] - A.L[s]
        for c in A.active(s):
            if A.disk_parent(c, s) is None:
                add(A.host(c, s), 0, -c.r * c.r * dz)
            inner = sum(e.r * e.r for e in A.disk_children(c, s))
            add(A.disk_owner(c, s), 0, (c.r * c.r - inner) * dz)
    for sp in A.sphs:
        if A.sphere_parent(sp) is None:
            add(A.sphere_outside(sp), 0, -Fraction(4, 3) * sp.r ** 3)
        inner = sum(t.r ** 3 for t in A.sphs if t.r < sp.r and A.sphere_parent(t) is sp)
        add(A.sphere_owner(sp), 0, Fraction(4, 3) * (sp.r ** 3 - inner))
    return ({r: (a, b) for r, (a, b) in vol.items()}, {i: (a, b) for i, (a, b) in by_feature.items()})


# ----------------------------------------------------------------------------- sampling and the hand-off

@dataclass
class Handoff:
    points: list                    # metres, (x, y, z)
    facets: list                    # each [outer, hole, ...] of point indices
    face_of_facet: list             # facet -> complex face index
    locked: list                    # facet indices of the sampled triangles
    region_points: list
    h: object
    max_points: int
    estimate: float
    runs: list                      # sampled cylinder sides: dicts
    spheres: dict                   # sphere feature index -> dict
    exterior: dict                  # for thermal.steady3d: "f<i>" -> provenance names of an exterior face
    interior: dict                  # face index -> provenance name of an interior face


def _size(A, o):
    if o is None or o.void:
        return None
    return o.size if o.size is not None else A.opts["size"]


def _region_order(A) -> list:
    """The meshed regions in the order ``_region_points`` names them: by their first atom (the prism
    cells, then the disk pieces, then the spheres), so the estimate sums in the same order as before."""
    seen: dict = {}
    owners = [A.cell_owner[c.index] for c in A.cx0.cells]
    owners += [A.disk_owner(c, s) for c in A.cyls for s in c.slabs]
    owners += [A.sphere_owner(sp) for sp in A.sphs]
    for o in owners:
        if not o.void:
            seen.setdefault(o.region, None)
    return list(seen)


def _check_estimate(comp, estimate, opts) -> None:
    if estimate > opts["element_count_limit"]:
        raise GeometryError(f"component {comp.name!r}: about {estimate:.0f} tetrahedra from the element sizes "
                            "(T = 6.3 sum(V/s^3), s the element size, smaller in thin layers and gaps); "
                            f"the limit is {opts['element_count_limit']} (mesh.element_count_limit)",
                            path="mesh.element_count_limit", code="E-MESH-ESTIMATE")


def _thin_size(h, t):
    """s_p = min(h, LFS_SIZE_FACTOR t), in metres from h and t in metres: the size a piece of thickness t is meshed at, which the estimate
    counts it at and the sampler samples a thin nested gap at (one function for both)."""
    return min(h, E.LFS_SIZE_FACTOR * t)


def _ceil_sqrt(n: int) -> int:
    r = math.isqrt(int(n))
    return r if r * r == n else r + 1


def _disk_gap(c, p) -> int:
    """The least gap (pm, rounded down) between disk c and its parent disk p: p.r - c.r - |centre offset|."""
    return int(p.r - c.r - _ceil_sqrt((p.cx - c.cx) ** 2 + (p.cy - c.cy) ** 2))


def _sphere_gap(sp, p) -> int:
    """The least gap (pm, rounded down) between sphere sp and its parent sphere p."""
    return int(p.r - sp.r - _ceil_sqrt(sum((p.c[a] - sp.c[a]) ** 2 for a in range(3))))


def _nested_gaps(A) -> list:
    """Every nested pair whose sampled surfaces could meet: ``(outer, inner, t, owner, z0, z1)`` with surfaces
    named ``("column", k)`` or ``("sphere", i)``, t the exact least gap (pm, rounded down), owner the gap's region
    owner and z0..z1 (pm) where the pair is nested. A disk in its parent disk (per slab), a sphere in its parent sphere, and a sphere in its innermost
    cylinder (when no sphere holds it)."""
    out = []
    for c in A.cyls:
        for s in c.slabs:
            p = A.disk_parent(c, s)
            if p is not None:
                out.append((("column", p.column), ("column", c.column), _disk_gap(c, p), A.disk_owner(p, s),
                            A.L[s], A.L[s + 1]))
    for sp in A.sphs:
        p = A.sphere_parent(sp)
        if p is not None:
            out.append((("sphere", p.i), ("sphere", sp.i), _sphere_gap(sp, p), A.sphere_owner(p),
                        sp.c[2] - sp.r, sp.c[2] + sp.r))
            continue
        host, s, cyls = A.host_sph[sp.i]
        if cyls:
            e = min(cyls, key=lambda c: c.r)
            t = int(e.r - _ceil_sqrt((e.cx - sp.c[0]) ** 2 + (e.cy - sp.c[1]) ** 2) - sp.r)
            out.append((("column", e.column), ("sphere", sp.i), t, A.disk_owner(e, s), sp.c[2] - sp.r, sp.c[2] + sp.r))
    return out


def _offset_gap(a, d, h, sphere):
    """Form A′ (review of #487, finding 11): the integrals of an off-centre gap of local thickness
    t = a - d cos(angle) (a = R - r, d the centre offset, metres) over the angle, in closed form. The angle is
    theta in [0, 2 pi) around a disk pair and u = cos(phi) in [-1, 1] over a sphere pair (sin phi d phi = du).
    "Thin" is where s = LFS_SIZE_FACTOR t < h. Returns (M, I0, I1, I2, J): the whole measure (2 pi or 2), the
    thin part's measure, and over the thin part the integrals of 1/t, 1/t^2 and t."""
    k = E.LFS_SIZE_FACTOR
    tc = h / k                                         # thin where t < tc
    lo, hi = a - d, a + d
    if sphere:
        t1 = min(hi, tc)
        if t1 <= lo:
            return 2.0, 0.0, 0.0, 0.0, 0.0
        # u from (a - t1) / d to 1 is t from t1 down to lo; du = -dt / d
        return (2.0, (t1 - lo) / d, math.log(t1 / lo) / d, (1 / lo - 1 / t1) / d, (t1 ** 2 - lo ** 2) / (2 * d))
    if tc <= lo:
        return 2 * math.pi, 0.0, 0.0, 0.0, 0.0
    c = 1.0 if tc >= hi else (a - tc) / d             # thin where cos theta > c
    th = math.pi if tc >= hi else math.acos(max(-1.0, min(1.0, c)))
    q = math.sqrt(a * a - d * d)
    # F1 = int dtheta / (a - d cos theta), F2 = int dtheta / (a - d cos theta)^2, from 0 to th (th <= pi)
    f1 = (2 / q) * (math.pi / 2 if th >= math.pi else math.atan(math.sqrt((a + d) / (a - d)) * math.tan(th / 2)))
    f2 = d * math.sin(th) / (q * q * (a - d * math.cos(th))) + a / (q * q) * f1
    return 2 * math.pi, 2 * th, 2 * f1, 2 * f2, 2 * (a * th - d * math.sin(th))


def _offset_thin(volume_m3, a, d, h, sphere):
    """Form A′'s thin term of an off-centre gap: the integral of 1/s^3 - 1/h^3 over its volume, s =
    LFS_SIZE_FACTOR t, the volume spread over the angle in proportion to t (so it totals the exact volume)."""
    k = E.LFS_SIZE_FACTOR
    M, I0, I1, I2, J = _offset_gap(a, d, h, sphere)
    w = volume_m3 / (M * a)
    return w * (I2 / k ** 3 - J / h ** 3)


def _offset_side(area_m2, ring_m, s, a, d, h, sphere):
    """Form A′'s grading sums of one sampled surface's side facing an off-centre gap: the face sum
    A (1/s^2 - 1/h_side^2) and the ring sum L (1/s - 1/h_side) with h_side = LFS_SIZE_FACTOR t where the gap is
    thin and h elsewhere, A and L spread evenly over the angle. Returns (face, edge)."""
    k = E.LFS_SIZE_FACTOR
    M, I0, I1, I2, J = _offset_gap(a, d, h, sphere)
    rest = (1 / h ** 2) if s < h else (1 / s ** 2)
    rest1 = (1 / h) if s < h else (1 / s)
    face = area_m2 / M * max(0.0, M / s ** 2 - I2 / k ** 2 - (M - I0) * rest)
    edge = ring_m / M * max(0.0, M / s - I1 / k - (M - I0) * rest1)
    return face, edge


def _curved_thin_excess(A, region_h) -> float:
    """What thin curved pieces add to sum(V / h^3), as ``E._thin_excess`` adds thin prism gaps: each piece's
    volume V_p counts 1 / s_p^3 - 1 / h^3 with s_p = min(h, LFS_SIZE_FACTOR t_p), h its region's size.
    The pieces and their thickness t_p: each cylinder (min(height, 2r)); the gap between each cap and the
    next level beyond it, over the disk (that gap); each annulus between a disk and its direct parent in a
    slab (the radial gap); each sphere (2r) and each shell between a sphere and its parent (the least
    radial gap). ``_thin_excess`` sees only faces of the prism complex, which has none of these, so no
    volume is counted twice; a piece thicker than h / LFS_SIZE_FACTOR adds nothing."""
    total = 0.0

    def add(volume_m3, t_pm, region):
        h = region_h.get(region)
        if h is None or volume_m3 <= 0 or t_pm <= 0:
            return
        hm, s = _m(h), _thin_size(_m(h), _m(t_pm))
        if s < hm:
            nonlocal total
            total += volume_m3 * (1 / s ** 3 - 1 / hm ** 3)

    pi = math.pi
    for c in A.cyls:
        if c.owner.void:
            continue
        height = c.z1 - c.z0
        total_v = pi * _m(c.r) ** 2 * _m(height)
        add(total_v, min(height, 2 * c.r), c.owner.region)
        for z, step in ((c.z0, -1), (c.z1, 1)):
            beyond = [w for w in A.L if (w - z) * step > 0]
            if not beyond:
                continue
            w = min(beyond, key=lambda v: abs(v - z))
            s = A.L.index(min(z, w))
            owners = [A.cell_owner[A.at[(fi, s)].index] for fi in A._rects_meeting_disk(c.cx, c.cy, c.r)]
            for o in {o.region: o for o in owners if not o.void}.values():
                add(pi * _m(c.r) ** 2 * _m(abs(w - z)), abs(w - z), o.region)
        for s in c.slabs:
            p = A.disk_parent(c, s)
            if p is None:
                continue
            o = A.disk_owner(p, s)
            if not o.void:
                v = pi * (_m(p.r) ** 2 - _m(c.r) ** 2) * _m(A.L[s + 1] - A.L[s])
                d = math.hypot(_m(p.cx - c.cx), _m(p.cy - c.cy))
                h = region_h.get(o.region)
                if d > 0 and h is not None:            # form A′: at the local thickness
                    total += _offset_thin(v, _m(p.r - c.r), d, _m(h), sphere=False)
                else:
                    add(v, _disk_gap(c, p), o.region)
    for sp in A.sphs:
        if not sp.owner.void:
            add(4 / 3 * pi * _m(sp.r) ** 3, 2 * sp.r, sp.owner.region)
        p = A.sphere_parent(sp)
        if p is not None and not p.owner.void:
            v = 4 / 3 * pi * (_m(p.r) ** 3 - _m(sp.r) ** 3)
            d = math.sqrt(sum(_m(p.c[a] - sp.c[a]) ** 2 for a in range(3)))
            h = region_h.get(p.owner.region)
            if d > 0 and h is not None:                # form A′: at the local thickness
                total += _offset_thin(v, _m(p.r - sp.r), d, _m(h), sphere=True)
            else:
                add(v, max(_sphere_gap(sp, p), 1), p.owner.region)
    return total


def _need_size(A, o):
    h = _size(A, o)
    if h is None and o is not None and not o.void:
        raise GeometryError(f"component {A.comp.name!r}: region {o.region!r} has no element size; give "
                            "mesh.element_size", path="mesh.element_size", code="E-KEY-MISSING")
    return h


def _surface_size(A, *owners):
    return min(h for h in (_need_size(A, o) for o in owners) if h is not None)


def _gap_caps(A):
    """The sampling size each nested thin gap asks of its two surfaces: ``_thin_size(h, t)`` with h the gap
    region's size, where that is below h. Columns as ``[(column, z0, z1, size m)]`` (z in pm), spheres as
    ``{index: size m}``. A document without a thin nested gap gets none, so its sampling is unchanged."""
    cols, sphs = [], {}
    for outer, inner, t, owner, z0, z1 in _nested_gaps(A):
        h = _size(A, owner)
        if h is None or t <= 0 or _thin_size(_m(h), _m(t)) >= _m(h):
            continue
        s_p = _thin_size(_m(h), _m(t))
        for kind, k in (outer, inner):
            if kind == "sphere":
                sphs[k] = min(sphs.get(k, s_p), s_p)
            else:
                cols.append((k, z0, z1, s_p))
    return cols, sphs


def _side_runs(A):
    """The cylinder side runs the sampler samples, in its order: ``(column, pieces, levels pm, h_s pm, h_s m,
    gap)``, h_s the smaller region size on the two sides of the run's pieces, or s_p of a thin nested gap
    that overlaps the run (``gap`` True). ``_sample`` samples them and ``_surface_excess`` counts them."""
    L = A.L
    col_caps, _ = _gap_caps(A)
    by_col: dict = {}
    for p in A.pieces:
        by_col.setdefault(p[0], []).append(p)
    out = []
    for k, ps in sorted(by_col.items()):
        ps.sort(key=lambda p: p[1])
        groups = [[ps[0]]]
        for p in ps[1:]:
            if p[1] == groups[-1][-1][2] + 1:
                groups[-1].append(p)
            else:
                groups.append([p])
        for g in groups:
            levels = sorted({L[p[1]] for p in g} | {L[p[2] + 1] for p in g})
            hs = min(_surface_size(A, p[4], p[5]) for p in g)
            hs_m, gap = _m(hs), False
            for kk, z0, z1, s_p in col_caps:
                if kk == k and z0 < levels[-1] and levels[0] < z1 and s_p < hs_m:
                    hs_m, gap = s_p, True
            out.append((k, g, levels, hs, hs_m, gap))
    return out


def _side_segments(r_m, levels_m, h_m) -> int:
    """The points per ring ``builder.cylinder_side`` takes for these arguments, by its documented rule and
    without sampling: ``circle_segments(r, h)``, raised in steps of 8 until every interval is at least
    half a ring spacing (sqrt 3 / 2 of a chord) high."""
    from meshloom import builder
    m = builder.circle_segments(r_m, h_m)
    dz = min(b - a for a, b in zip(levels_m, levels_m[1:]))
    while dz / (math.sqrt(3.0) / 2.0 * (2 * math.pi * r_m / m)) < 0.5:
        m += 8
    return m


def _surface_excess(A, cx, region_h) -> float:
    """What fine sampled surfaces add to sum(V / h^3) (review of #487, finding 11): meshloom triangulates a
    locked sampled surface at its own edge s and grades each side back up to that side's size, the layer
    #471's transition terms count between planar faces of different sizes. With h_f = s and their frozen
    constants, per sampled surface of exact area A and each side where s < h_side:
    TRANSITION_FACE A (1/s^2 - 1/h_side^2), and per end ring of a side run (length L) TRANSITION_EDGE
    L (1/s - 1/h_side). s is a side run's chord 2 pi r / m (m as ``cylinder_side`` takes it) or a sphere's
    edge 1.0515 r / n (n = ``sphere_frequency``), from the sampler's arithmetic without sampling. h_side is
    the size the estimate gives the piece on that side next to the surface, ``_thin_size(h, t)``: an
    annulus at its least gap, a disk or ball at its diameter (a cylinder at min(height, 2r)), elsewhere h;
    so a thin gap's side, already counted at s_p, adds nothing. A void side adds nothing."""
    from meshloom import builder
    face = edge = 0.0
    pi = math.pi

    def h_side(owner, t_pm):
        if owner is None or owner.void or owner.region not in region_h:
            return None
        h = _m(region_h[owner.region])
        return h if t_pm is None else _thin_size(h, _m(t_pm))

    def add(area, ring, s, hs):
        nonlocal face, edge
        if hs is not None and s < hs:
            face += area * (1 / s ** 2 - 1 / hs ** 2)
            edge += ring * (1 / s - 1 / hs)

    def side(area, ring, s, owner, t_pm, pair, sphere):
        """One side: at the local thickness of its gap when that gap is off-centre (form A′: ``pair`` is
        (a, d) in metres with d > 0), else at ``h_side(owner, t_pm)`` (form A)."""
        nonlocal face, edge
        if pair is not None and pair[1] > 0 and owner is not None and not owner.void \
                and owner.region in region_h:
            f_, e_ = _offset_side(area, ring, s, pair[0], pair[1], _m(region_h[owner.region]), sphere)
            face += f_
            edge += e_
        else:
            add(area, ring, s, h_side(owner, t_pm))

    for k, g, levels, _hs, hs_m, _gap in _side_runs(A):
        d = A.columns[k][0]
        r = _m(d.r)
        s = 2 * pi * r / _side_segments(r, [_m(z) for z in levels], hs_m)
        for j, (_k, s0, s1, c, outside, inside) in enumerate(g):
            area = 2 * pi * r * _m(A.L[s1 + 1] - A.L[s0])
            ends = (j == 0) + (j == len(g) - 1)
            ring = ends * 2 * pi * r
            kids = A.disk_children(c, s0)
            t_in = (max(0, min(_disk_gap(e, c) for e in kids)) if kids else min(c.z1 - c.z0, 2 * c.r))
            parent = A.disk_parent(c, s0)
            t_out = _disk_gap(c, parent) if parent is not None else None
            # an off-centre gap at its local thickness (form A′): one child, or the parent
            p_in = ((_m(c.r - kids[0].r), math.hypot(_m(c.cx - kids[0].cx), _m(c.cy - kids[0].cy)))
                    if len(kids) == 1 else None)
            p_out = ((_m(parent.r - c.r), math.hypot(_m(parent.cx - c.cx), _m(parent.cy - c.cy)))
                     if parent is not None else None)
            side(area, ring, s, inside, t_in, p_in, sphere=False)
            side(area, ring, s, outside, t_out, p_out, sphere=False)
    caps = _gap_caps(A)[1]
    by_i = {sp.i: sp for sp in A.sphs}
    for f in cx.faces:
        if f.kind != "sphere":
            continue
        sp = by_i[f.sphere]
        r = _m(sp.r)
        hs = _m(_surface_size(A, f.minus, f.plus))
        n = builder.sphere_frequency(r, min(hs, caps.get(sp.i, hs)))
        s = 1.0515 * r / n
        kids = [c for c in A.sphs if A.sphere_parent(c) is sp]
        t_in = max(0, min(_sphere_gap(c, sp) for c in kids)) if kids else 2 * sp.r
        parent = A.sphere_parent(sp)
        if parent is not None:
            t_out = _sphere_gap(sp, parent)
        else:
            host, sl, cyls = A.host_sph[sp.i]
            e = min(cyls, key=lambda c: c.r) if cyls else None
            t_out = (int(e.r - _ceil_sqrt((e.cx - sp.c[0]) ** 2 + (e.cy - sp.c[1]) ** 2) - sp.r)
                     if e is not None else None)
        area = 4 * pi * r * r
        dist = lambda u, v: math.sqrt(sum(_m(u.c[a] - v.c[a]) ** 2 for a in range(3)))  # noqa: E731
        p_in = (_m(sp.r - kids[0].r), dist(sp, kids[0])) if len(kids) == 1 else None
        p_out = (_m(parent.r - sp.r), dist(parent, sp)) if parent is not None else None
        side(area, 0.0, s, A.sphere_owner(sp), t_in, p_in, sphere=True)
        side(area, 0.0, s, A.sphere_outside(sp), t_out, p_out, sphere=True)
    return E.TRANSITION_FACE * face + E.TRANSITION_EDGE * edge


def _sample(A, cx):
    """Sample every cylinder side run and sphere with meshloom's public samplers; the two surfaces of a
    thin nested gap at ``_thin_size`` (``_gap_caps``), so their sampled facets stay apart."""
    from meshloom import builder
    import numpy as np
    L = A.L
    _, sph_caps = _gap_caps(A)
    runs = []
    piece_face = {(f.column, f.z[0]): f.index for f in cx.faces if f.kind == "cylinder"}
    for k, g, levels, hs, hs_m, gap in _side_runs(A):
        d = A.columns[k][0]
        aligned = {"aligned_rings": True} if A.opts.get("cylinder_rings") == "aligned" else {}
        out = builder.cylinder_side((_m(d.cx), _m(d.cy)), _m(d.r), [_m(z) for z in levels], h=hs_m, **aligned)
        runs.append({"column": k, "levels": levels, "h": round(hs_m * PM_PER_M) if gap else hs, "gap": gap,
                     "out": out, "segments": int(out["segments"]),
                     "faces": [piece_face[(k, L[p[1]])] for p in g], "pieces": g})
    spheres = {}
    for f in cx.faces:
        if f.kind != "sphere":
            continue
        sp = next(t for t in A.sphs if t.i == f.sphere)
        hs = _surface_size(A, f.minus, f.plus)
        gap = sph_caps.get(sp.i, _m(hs)) < _m(hs)
        if gap:
            hs = round(sph_caps[sp.i] * PM_PER_M)
        n = builder.sphere_frequency(_m(sp.r), sph_caps[sp.i] if gap else _m(hs))
        out = builder.sphere_patch(tuple(_m(v) for v in sp.c), _m(sp.r), frequency=n)
        pts, tri = out["points"], out["triangles"]
        c = np.array([_m(v) for v in sp.c])
        nrm = np.cross(pts[tri[:, 1]] - pts[tri[:, 0]], pts[tri[:, 2]] - pts[tri[:, 0]])
        nrm /= np.linalg.norm(nrm, axis=1)[:, None]
        inradius = float(np.min(np.abs(np.einsum("ij,ij->i", pts[tri[:, 0]] - c, nrm))))
        spheres[sp.i] = {"face": f.index, "h": hs, "gap": gap, "out": out, "frequency": n, "inradius": inradius}
    return runs, spheres


def _ring_inradius(out, cx_m, cy_m) -> float:
    """The least distance from the axis to a sampled side's ring edges: the side's convex bands (each the
    hull of two rings) contain the cylinder of this radius."""
    import numpy as np
    pts = np.asarray(out["points"], float)
    ring = np.asarray(out["rings"][0])
    a, b = pts[ring, :2], pts[np.roll(ring, -1), :2]
    e = b - a
    cross = np.abs(e[:, 0] * (cy_m - a[:, 1]) - e[:, 1] * (cx_m - a[:, 0]))
    return float(np.min(cross / np.linalg.norm(e, axis=1)))


def _check_apart(A, runs, spheres) -> None:
    """The hand-off assertion of rule (b): every sampled point of the inner surface of a nested pair lies
    strictly inside the cylinder (or ball) of the outer surface's sampled inradius, which the outer sampled
    solid contains: a side's band is the hull of two rings, each holding the disk of the ring's inradius, and
    a sphere's polyhedron holds the ball of its least facet distance. The test is sufficient, not necessary:
    a point beyond the inradius may still be inside. It always holds for what the sampler produces: an inner
    point lies on its exact surface, at least t inside the outer exact surface, and ``_gap_caps`` samples both
    surfaces of a gap t at s_p = min(h, 1.2 t), whose sagitta s_p^2 / (8R) <= 0.18 t^2 / R is below t because
    t < R. If it ever fails, the document is refused here, naming both features, rather than handed to
    meshloom with crossing facets."""
    import numpy as np
    comp = A.comp
    margin = 1e-9                                       # relative; far above the float error of the distances
    by_i = {sp.i: sp for sp in A.sphs}

    def side(k, z0, z1):
        return [r for r in runs if r["column"] == k and r["levels"][0] < z1 and z0 < r["levels"][-1]]

    def points(surface, z0, z1):
        kind, k = surface
        if kind == "sphere":
            return [np.asarray(spheres[k]["out"]["points"], float)] if k in spheres else []
        out = []
        for r in side(k, z0, z1):
            p = np.asarray(r["out"]["points"], float)
            out.append(p[(p[:, 2] >= _m(z0)) & (p[:, 2] <= _m(z1))])
        return out

    def feature(surface, z0, z1):
        kind, k = surface
        if kind == "sphere":
            return by_i[k]
        return next(A.cyl_in(k, s) for s in range(A.nslab) if A.L[s] < z1 and z0 < A.L[s + 1]
                    and A.cyl_in(k, s) is not None)

    for outer, inner, t, owner, z0, z1 in _nested_gaps(A):
        inner_pts = points(inner, z0, z1)
        if not inner_pts:
            continue
        q = np.concatenate(inner_pts)
        if outer[0] == "sphere":
            if outer[1] not in spheres:
                continue
            o = by_i[outer[1]]
            c = np.array([_m(v) for v in o.c])
            pairs = [(spheres[outer[1]]["inradius"], _m(o.r), np.linalg.norm(q - c, axis=1))]
        else:
            d = A.columns[outer[1]][0]
            c = np.array([_m(d.cx), _m(d.cy)])
            dist = np.linalg.norm(q[:, :2] - c, axis=1)
            pairs = [(_ring_inradius(r["out"], c[0], c[1]), _m(d.r), dist) for r in side(outer[1], z0, z1)]
        for inradius, radius, dist in pairs:
            if dist.size and float(dist.max()) >= inradius * (1 - margin):
                a, b = feature(outer, z0, z1), feature(inner, z0, z1)
                kinds = {("column", "column"): "cylinders", ("sphere", "sphere"): "spheres"}
                what = kinds.get((outer[0], inner[0]))
                words = (f"{what} {a.f.name!r} and {b.f.name!r}" if what else
                         f"sphere {b.f.name!r} and cylinder {a.f.name!r}")
                unit = comp.pm_per_unit
                sag = (radius - inradius) * PM_PER_M / unit
                _refuse(f"{words} are {_num(t, comp)} {comp.length_unit} apart, closer than their sampling "
                        f"({sag:.3g} {comp.length_unit}) can keep apart", _path(comp, b.i))


def _edge_points(loops_of):
    """Every pm point of the planar facets put into the axis-aligned edges it lies on (``_handoff``'s rule)."""
    allpts = sorted({p for loops in loops_of for lp in loops for p in lp})
    lines: dict = {}
    for p in allpts:
        for a in range(3):
            key = (a,) + tuple(p[b] for b in range(3) if b != a)
            lines.setdefault(key, []).append(p[a])
    for v in lines.values():
        v.sort()
    index = {p: i for i, p in enumerate(allpts)}
    out = []
    for loops in loops_of:
        fl = []
        for lp in loops:
            full = []
            n = len(lp)
            for i in range(n):
                p, q = lp[i], lp[(i + 1) % n]
                full.append(index[p])
                a = next(b for b in range(3) if p[b] != q[b])
                key = (a,) + tuple(p[b] for b in range(3) if b != a)
                line = lines[key]
                lo, hi = sorted((p[a], q[a]))
                between = line[bisect.bisect_right(line, lo):bisect.bisect_left(line, hi)]
                if p[a] > q[a]:
                    between = between[::-1]
                for c in between:
                    r = list(p)
                    r[a] = c
                    full.append(index[tuple(r)])
            fl.append(full)
        out.append(fl)
    return allpts, out


def _handoff(A, cx) -> Handoff:
    import numpy as np
    sizes: dict = dict.fromkeys(_region_order(A))
    owners = [A.cell_owner[c.index] for c in A.cx0.cells] + [c.owner for c in A.cyls] + [s.owner for s in A.sphs]
    owners += [A.disk_owner(c, s) for c in A.cyls for s in c.slabs] + [A.sphere_owner(s) for s in A.sphs]
    for o in owners:
        if o.void or o.region not in sizes:
            continue
        h = _need_size(A, o)
        sizes[o.region] = h if sizes[o.region] is None else min(sizes[o.region], h)
    region_h = dict(sizes)
    for c in A.cx0.cells:
        if not c.void and c.region not in region_h:
            region_h[c.region] = _need_size(A, A.cell_owner[c.index])
    estimate = E.TETRAHEDRA_PER_VOLUME * (sum(cx.volume_m3(r) / _m(h) ** 3 for r, h in sizes.items())
                                          + E._thin_excess(A.cx0, region_h) + _curved_thin_excess(A, region_h)
                                          + _surface_excess(A, cx, region_h))
    _check_estimate(A.comp, estimate, A.opts)          # before sampling: a too-thin piece is refused as thin
    runs, spheres = _sample(A, cx)
    _check_apart(A, runs, spheres)
    planar = [f for f in cx.faces if f.kind == "plane"]
    pm_loops = [[lp for lp in f.loops if not isinstance(lp, tuple)] for f in planar]
    allpts, pm_facets = _edge_points(pm_loops)
    points = [tuple(_m(c) for c in p) for p in allpts]
    ring_at: dict = {}                                  # (column, z pm) -> global point indices, ccw from +z
    tri_facets = []                                     # (face index, [i, j, k])
    for run in runs:
        out = run["out"]
        base = len(points)
        points.extend(tuple(float(v) for v in p) for p in out["points"])
        for z, ring in zip(run["levels"], out["rings"]):
            ring_at[(run["column"], z)] = [base + int(i) for i in ring]
        zs = np.asarray(out["points"])[:, 2]
        bounds = [(_m(A.L[p[1]]), _m(A.L[p[2] + 1]), fi) for p, fi in zip(run["pieces"], run["faces"])]
        for t in np.asarray(out["triangles"]).tolist():
            lo, hi = min(zs[t]), max(zs[t])
            fi = next(fi for za, zb, fi in bounds if za <= lo and hi <= zb)
            tri_facets.append((fi, [base + int(v) for v in t]))
    for sp_i, sd in spheres.items():
        out = sd["out"]
        base = len(points)
        points.extend(tuple(float(v) for v in p) for p in out["points"])
        for t in np.asarray(out["triangles"]).tolist():
            tri_facets.append((sd["face"], [base + int(v) for v in t]))
    facets, face_of_facet = [], []
    for f, loops in zip(planar, pm_facets):
        circles = [lp for lp in f.loops if isinstance(lp, tuple)]
        if circles:                                   # a disk or annulus: circles only
            rings = []
            for j, (_, k, z) in enumerate(circles):
                ring = ring_at[(k, z)]
                rings.append(ring if j == 0 else ring[::-1])
            loops = rings
        for k, z in f.holes:
            loops = loops + [ring_at[(k, z)][::-1]]
        facets.append(loops)
        face_of_facet.append(f.index)
    locked = []
    for fi, tri in tri_facets:
        locked.append(len(facets))
        facets.append([tri])
        face_of_facet.append(fi)
    A.point_search = []
    region_points = _region_points(A, cx, runs, spheres)
    cx.point_search = A.point_search
    hs = {r: _m(h) for r, h in sizes.items()}
    h = next(iter(hs.values())) if len(set(hs.values())) == 1 else hs
    exterior = {f"f{f.index}": sorted(f.provenance) for f in cx.faces if f.exterior}
    interior = {}
    for f in cx.faces:
        if not f.exterior:
            for j, n in enumerate(sorted(f.provenance)):
                interior[(f.index, j)] = n
    return Handoff(points, facets, face_of_facet, locked, region_points, h, A.opts["element_count_limit"], estimate,
                   runs, spheres, exterior, interior)


def _region_points(A, cx, runs, spheres):
    """One exact interior point per bounded component, named by its region (None for an enclosed void):
    the atoms of the complex (prism complex cells outside the disks and spheres, disk pieces per slab and
    sphere shells) joined where no face separates them."""
    nslab, rc = A.nslab, A.rc
    cells = A.cx0.cells
    atoms, owner = [], []
    index = {}

    def atom(key, o):
        index[key] = len(atoms)
        atoms.append(key)
        owner.append(o)

    for c in cells:
        atom(("cell", c.index), A.cell_owner[c.index])
    for c in A.cyls:
        for s in c.slabs:
            atom(("disk", c.i, s), A.disk_owner(c, s))
    for sp in A.sphs:
        atom(("sph", sp.i), A.sphere_owner(sp))
    parent = list(range(len(atoms)))
    touches = [False] * len(atoms)

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def join(a, b):
        if _joined(owner[a], owner[b]):
            parent[find(a)] = find(b)

    at = {(c.fine, c.slab): c.index for c in cells}
    for k in rc.curves:
        for s in range(nslab):
            if k.left is None or k.right is None:
                inside = k.left if k.right is None else k.right
                touches[index[("cell", at[(inside, s)])]] = True
                continue
            join(index[("cell", at[(k.left, s)])], index[("cell", at[(k.right, s)])])
    for c in cells:
        if c.slab == 0 or c.slab == nslab - 1:
            touches[index[("cell", c.index)]] = True
        if c.slab + 1 < nslab:
            join(index[("cell", c.index)], index[("cell", at[(c.fine, c.slab + 1)])])

    def host_cells(c, s):
        return [index[("cell", at[(fi, s)])] for fi in A._rects_meeting_disk(c.cx, c.cy, c.r)]

    def around(c, s):
        """The atoms just outside cylinder c's disk in slab s (where c is not active)."""
        outer = [e for e in A.active(s) if e.contains(c)]
        if outer:
            return [index[("disk", min(outer, key=lambda e: e.r).i, s)]]
        return host_cells(c, s)

    for c in A.cyls:
        for s in c.slabs:
            me = index[("disk", c.i, s)]
            p = A.disk_parent(c, s)
            for o in ([index[("disk", p.i, s)]] if p is not None else host_cells(c, s)):
                join(me, o)
            for t, step in ((s - 1, -1), (s + 1, 1)):
                nxt = A.cyl_in(c.column, t) if 0 <= t < nslab else None
                if nxt is not None:
                    join(me, index[("disk", nxt.i, t)])
                elif t < 0 or t >= nslab:
                    touches[me] = True
                else:
                    for o in around(c, t):
                        join(me, o)
    for sp in A.sphs:
        me = index[("sph", sp.i)]
        p = A.sphere_parent(sp)
        if p is not None:
            join(me, index[("sph", p.i)])
            continue
        host, s, cyls = A.host_sph[sp.i]
        if cyls:
            join(me, index[("disk", min(cyls, key=lambda e: e.r).i, s)])
        else:
            box = (sp.c[0] - sp.r, sp.c[0] + sp.r, sp.c[1] - sp.r, sp.c[1] + sp.r)
            for fi in A._rects_meeting_box(*box):
                join(me, index[("cell", at[(fi, s)])])

    comps: dict = {}
    for i in range(len(atoms)):
        comps.setdefault(find(i), []).append(i)
    seg = {}
    for run in runs:
        seg[run["column"]] = run["segments"]
    out = []
    for root in sorted(comps, key=lambda r: min(comps[r])):
        members = comps[root]
        o = owner[members[0]]
        void = o.void
        if void and any(touches[i] for i in members):
            continue
        order = sorted(members, key=lambda i: {"sph": 0, "disk": 1, "cell": 2}[atoms[i][0]])
        point = None
        for i in order:
            point = _atom_point(A, atoms[i], seg, spheres)
            if point is not None:
                break
        if point is None:                                   # every fixed candidate lies in an obstacle
            point = _searched_point(A, [atoms[i] for i in order], seg, spheres, o)
        out.append((point, None if void else o.region))
    return out


#: the most boxes the dyadic walk of ``_searched_point`` visits for one bounded component. A box is
#: visited only if it meets the free region (pruned boxes lie wholly inside an obstacle), so the
#: walk's frontier is about (obstacle perimeter / box size) boxes per level. 20000 boxes find any free
#: pocket wider than about 1e-4 of the searched rectangle (a 1e-4-pitch gap in a 5 x 5 array, review
#: of #487, G-RP4) and take about a second in exact rationals.
SEARCH_BOXES = 20000


def _searched_point(A, keys, seg, spheres, o):
    """An exact interior point of a bounded component whose fixed candidates all failed (review of #487,
    finding 1): first the midpoints of the gaps between neighbouring obstacles, then a breadth-first
    dyadic walk over each atom's box that skips boxes lying wholly inside an obstacle. The atom is open
    (a cell interior less closed disks and balls) with positive volume, so it holds a ball of radius
    rho > 0 and some box centre lands in it once the boxes are smaller than rho; ``SEARCH_BOXES``
    bounds the walk. Records ``(atom, boxes, depth)`` in ``A.point_search``."""
    visited = depth = 0
    for key in keys:
        region = _atom_region(A, key, seg, spheres)
        if region is None:
            continue
        inside, blocked, box, cands = region
        for p in cands:
            if inside(p):
                A.point_search.append({"atom": key, "boxes": 0, "depth": 0, "how": "gap"})
                return p
        found, n, d = _walk(box, inside, blocked, SEARCH_BOXES - visited)
        visited, depth = visited + n, max(depth, d)
        if found is not None:
            A.point_search.append({"atom": key, "boxes": visited, "depth": depth, "how": "walk"})
            return found
        if visited >= SEARCH_BOXES:
            break
    size = _m(max(b - a for a, b in zip(*box))) / 2 ** depth if keys else 0.0
    where = _path(A.comp, o.index) if o.index >= 0 else f"geometry.components.{A.comp.name}"
    raise GeometryError(f"region {o.region!r}: no interior point found within {SEARCH_BOXES} search boxes "
                        f"(depth {depth}; a free piece narrower than about {size:.3g} m)", path=where)


def _walk(box, inside, blocked, budget):
    """Breadth-first dyadic subdivision of ``box`` ((lo, hi) in pm, exact): the first box centre, as metre
    doubles, that ``inside`` accepts; boxes ``blocked`` rejects are not split. ``(point, boxes, depth)``."""
    from collections import deque
    lo, hi = box
    axes = [a for a in range(3) if hi[a] > lo[a]]
    queue = deque([(tuple(lo), tuple(hi), 0)])
    visited = depth = 0
    while queue and visited < budget:
        lo, hi, d = queue.popleft()
        visited += 1
        depth = max(depth, d)
        mid = [Fraction(lo[a] + hi[a], 2) for a in range(3)]
        p = tuple(float(mid[a] / PM_PER_M) for a in range(3))
        if all(lo[a] < Fraction(p[a]) * PM_PER_M < hi[a] for a in axes) and inside(p):
            return p, visited, depth
        halves = [((lo[a], mid[a]), (mid[a], hi[a])) if a in axes else ((lo[a], hi[a]),) for a in range(3)]
        for hx in halves[0]:
            for hy in halves[1]:
                for hz in halves[2]:
                    child = ((hx[0], hy[0], hz[0]), (hx[1], hy[1], hz[1]))
                    if not blocked(child):
                        queue.append((child[0], child[1], d + 1))
    return None, visited, depth


def _box_in_disk(box, cx, cy, r2):
    (x0, y0, _), (x1, y1, _) = box
    return all((x - cx) ** 2 + (y - cy) ** 2 <= r2 for x in (x0, x1) for y in (y0, y1))


def _box_in_ball(box, c, r2):
    (x0, y0, z0), (x1, y1, z1) = box
    return all((x - c[0]) ** 2 + (y - c[1]) ** 2 + (z - c[2]) ** 2 <= r2 for x in (x0, x1) for y in (y0, y1)
               for z in (z0, z1))


def _box_outside_disk(box, cx, cy, r2):
    """The box (xy) has no point strictly inside the disk."""
    (x0, y0, _), (x1, y1, _) = box
    dx = max(x0 - cx, 0, cx - x1)
    dy = max(y0 - cy, 0, cy - y1)
    return dx * dx + dy * dy >= r2


def _box_outside_ball(box, c, r2):
    (lo, hi) = box
    d2 = sum(max(lo[a] - c[a], 0, c[a] - hi[a]) ** 2 for a in range(3))
    return d2 >= r2


def _gap_points(disks, rect, zs):
    """Midpoints (metre doubles) of the gaps between neighbouring disks and between a disk and the
    rectangle's sides, at the slab's sample heights: where an odd regular array leaves its interstices."""
    import itertools
    (x0, y0), (x1, y1) = rect
    out = []
    for (ax, ay, ar), (bx, by, br) in itertools.combinations(disks, 2):
        dist = math.hypot(bx - ax, by - ay)
        if dist <= ar + br or dist == 0:
            continue
        t = (ar + (dist - ar - br) / 2) / dist
        out.append((ax + (bx - ax) * t, ay + (by - ay) * t))
    for cx, cy, r in disks:
        for px, py in ((x0, cy), (x1, cy), (cx, y0), (cx, y1), (x0, y0), (x1, y0), (x0, y1), (x1, y1)):
            dist = math.hypot(px - cx, py - cy)
            if dist > r:
                t = (r + (dist - r) / 2) / dist
                out.append((cx + (px - cx) * t, cy + (py - cy) * t))
    return [(x / PM_PER_M, y / PM_PER_M, z) for x, y in out for z in zs]


def _atom_region(A, key, seg, spheres):
    """``(inside(p), blocked(box), box, gap candidates)`` of one atom, exact on pm rationals, or None."""
    kind = key[0]
    balls = [(sp.c, sp.r * sp.r) for sp in A.sphs]

    def free_of_balls(q, skip=()):
        return all(sum((q[a] - c[a]) ** 2 for a in range(3)) > r2 for c, r2 in balls if c not in skip)

    if kind == "cell":
        cell = A.cx0.cells[key[1]]
        s = cell.slab
        z0, z1 = A.L[s], A.L[s + 1]
        disks = [(e.cx, e.cy, e.r) for e in A.active(s)]
        rects = [((A.xs[i], A.ys[j]), (A.xs[i + 1], A.ys[j + 1])) for i in range(len(A.xs) - 1)
                 for j in range(len(A.ys) - 1) if A.grid[i][j] == cell.fine]
        if not rects:
            return None
        zs = [z for z in (_between(z0, z1, t) for t in (Fraction(1, 2), Fraction(1, 4), Fraction(3, 4)))
              if z is not None]
        x0 = min(r[0][0] for r in rects)
        y0 = min(r[0][1] for r in rects)
        x1 = max(r[1][0] for r in rects)
        y1 = max(r[1][1] for r in rects)

        def in_cell(q):
            return any(a[0] < q[0] < b[0] and a[1] < q[1] < b[1] for a, b in rects) and z0 < q[2] < z1

        def inside(p):
            q = [Fraction(v) * PM_PER_M for v in p]
            return in_cell(q) and all((q[0] - cx) ** 2 + (q[1] - cy) ** 2 > r * r for cx, cy, r in disks) and \
                free_of_balls(q)

        def blocked(box):
            (bx0, by0, _), (bx1, by1, _) = box
            if not any(a[0] < bx1 and bx0 < b[0] and a[1] < by1 and by0 < b[1] for a, b in rects):
                return True
            return any(_box_in_disk(box, cx, cy, r * r) for cx, cy, r in disks) or \
                any(_box_in_ball(box, c, r2) for c, r2 in balls)

        cands = []
        for rect in rects:
            near = [d for d in disks if not _box_outside_disk((rect[0] + (0,), rect[1] + (0,)), d[0], d[1],
                                                              d[2] * d[2])]
            cands += _gap_points([(float(cx), float(cy), float(r)) for cx, cy, r in near],
                                 ((float(rect[0][0]), float(rect[0][1])), (float(rect[1][0]), float(rect[1][1]))),
                                 zs)
        return inside, blocked, ((x0, y0, z0), (x1, y1, z1)), cands
    if kind == "disk":
        c = next(e for e in A.cyls if e.i == key[1])
        s = key[2]
        z0, z1 = A.L[s], A.L[s + 1]
        m = seg.get(c.column)
        ap2 = Fraction(_m(c.r) * (math.cos(math.pi / m) if m else 1.0)) ** 2 * PM_PER_M ** 2
        kids = [(e.cx, e.cy, e.r) for e in A.disk_children(c, s)]

        def inside(p):
            q = [Fraction(v) * PM_PER_M for v in p]
            return z0 < q[2] < z1 and (q[0] - c.cx) ** 2 + (q[1] - c.cy) ** 2 < ap2 and \
                all((q[0] - x) ** 2 + (q[1] - y) ** 2 > r * r for x, y, r in kids) and free_of_balls(q)

        def blocked(box):
            return _box_outside_disk(box, c.cx, c.cy, ap2) or \
                any(_box_in_disk(box, x, y, r * r) for x, y, r in kids) or \
                any(_box_in_ball(box, cc, r2) for cc, r2 in balls)

        zs = [z for z in (_between(z0, z1, t) for t in (Fraction(1, 2), Fraction(1, 4), Fraction(3, 4)))
              if z is not None]
        cands = _gap_points([(float(x), float(y), float(r)) for x, y, r in kids],
                            ((float(c.cx - c.r), float(c.cy - c.r)), (float(c.cx + c.r), float(c.cy + c.r))), zs)
        return inside, blocked, ((c.cx - c.r, c.cy - c.r, z0), (c.cx + c.r, c.cy + c.r, z1)), cands
    sp = next(t for t in A.sphs if t.i == key[1])
    rin = Fraction(spheres[sp.i]["inradius"] if sp.i in spheres else _m(sp.r) * 0.9) * PM_PER_M
    kids = [t for t in A.sphs if A.sphere_parent(t) is sp]

    def inside(p):
        q = [Fraction(v) * PM_PER_M for v in p]
        return sum((q[a] - sp.c[a]) ** 2 for a in range(3)) < rin * rin and \
            all(sum((q[a] - t.c[a]) ** 2 for a in range(3)) > t.r * t.r for t in kids)

    def blocked(box):
        return _box_outside_ball(box, sp.c, rin * rin) or any(_box_in_ball(box, t.c, t.r * t.r) for t in kids)

    lo = tuple(sp.c[a] - sp.r for a in range(3))
    hi = tuple(sp.c[a] + sp.r for a in range(3))
    return inside, blocked, (lo, hi), []


def _in_ball(p, sp, slack=0):
    return sum((Fraction(p[a]) * PM_PER_M - sp.c[a]) ** 2 for a in range(3)) <= (sp.r + slack) ** 2


def _in_disk(p, c):
    return (Fraction(p[0]) * PM_PER_M - c.cx) ** 2 + (Fraction(p[1]) * PM_PER_M - c.cy) ** 2 <= c.r ** 2


def _between(lo, hi, t):
    """A double strictly between the metre doubles of two pm values, at about the fraction t."""
    a, b = _m(lo), _m(hi)
    m = float(Fraction(a) + (Fraction(b) - Fraction(a)) * Fraction(t))
    return m if a < m < b else None


def _atom_point(A, key, seg, spheres):
    kind = key[0]
    if kind == "sph":
        sp = next(t for t in A.sphs if t.i == key[1])
        kids = [t for t in A.sphs if A.sphere_parent(t) is sp]
        rin = spheres[sp.i]["inradius"] if sp.i in spheres else _m(sp.r) * 0.9
        c = [_m(v) for v in sp.c]
        dirs = [(0, 0, 0)] + [(x, y, z) for x in (-1, 0, 1) for y in (-1, 0, 1) for z in (-1, 0, 1) if (x, y, z) != (0, 0, 0)]
        for frac in (0.5, 0.75, 0.9, 0.3):
            for d in dirs:
                n = math.sqrt(sum(v * v for v in d)) or 1.0
                p = tuple(c[a] + rin * frac * d[a] / n for a in range(3))
                if not any(_in_ball(p, t) for t in kids):
                    return p
        return None
    if kind == "disk":
        c = next(e for e in A.cyls if e.i == key[1])
        s = key[2]
        kids = A.disk_children(c, s)
        m = seg.get(c.column)
        ap = _m(c.r) * (math.cos(math.pi / m) if m else 1.0)
        zs = [z for z in (_between(A.L[s], A.L[s + 1], t) for t in (Fraction(1, 2), Fraction(1, 4), Fraction(3, 4)))
              if z is not None]
        for frac in (0.95, 0.75, 0.5, 0.25, 0.0):
            for j in range(64):
                th = 2 * math.pi * j / 64
                x, y = _m(c.cx) + ap * frac * math.cos(th), _m(c.cy) + ap * frac * math.sin(th)
                for z in zs:
                    p = (x, y, z)
                    if not any(_in_disk(p, e) for e in kids) and not any(_in_ball(p, t) for t in A.sphs):
                        return p
        return None
    cell = A.cx0.cells[key[1]]
    s = cell.slab
    disks = A.active(s)
    zs = [z for z in (_between(A.L[s], A.L[s + 1], t) for t in (Fraction(1, 2), Fraction(1, 4), Fraction(3, 4)))
          if z is not None]
    xs, ys = A.xs, A.ys
    for i in range(len(xs) - 1):
        for j in range(len(ys) - 1):
            if A.grid[i][j] != cell.fine:
                continue
            for tx, ty in ((Fraction(1, 2), Fraction(1, 2)), (Fraction(1, 8), Fraction(1, 8)),
                           (Fraction(7, 8), Fraction(1, 8)), (Fraction(1, 8), Fraction(7, 8)),
                           (Fraction(7, 8), Fraction(7, 8))):
                x, y = _between(xs[i], xs[i + 1], tx), _between(ys[j], ys[j + 1], ty)
                if x is None or y is None:
                    continue
                for z in zs:
                    p = (x, y, z)
                    if not any(_in_disk(p, e) for e in disks) and not any(_in_ball(p, t) for t in A.sphs):
                        return p
    return None


# ----------------------------------------------------------------------------- checks before the hand-off

def _check_rounding(A) -> None:
    """Rule H1 on the cylinder ends: two distinct z values (domain, prisms, cylinder ends) that round to
    one metre double are refused, naming both and giving both as written, in the component's length unit,
    in the engine's words (the prisms' own values: ``geometry_engine3d``)."""
    comp = A.comp
    comp_dom = comp.domain
    named = {comp_dom["zmin"]: ("domain.z0", -1), comp_dom["zmax"]: ("domain.z1", -1)}
    for p in A.P:
        for j, part in ((4, "z0"), (5, "z1")):
            named.setdefault(p.bounds[j], (p.part(part), p.feature_index))
    for c in A.cyls:
        for z, part in ((c.z0, "bottom"), (c.z1, "top")):
            named.setdefault(z, (f"{c.f.id}.{part}", c.i))
    values = sorted(v for v in named if comp_dom["zmin"] <= v <= comp_dom["zmax"])
    for u, w in zip(values, values[1:]):
        if _m(u) == _m(w):
            (na, ia), (nb, ib) = named[u], named[w]
            later = max(ia, ib)
            path = _path(comp, later) if later >= 0 else f"geometry.components.{comp.name}.domain"
            _refuse(f"{na} and {nb} round to the same coordinate {_m(u)!r} m "
                    f"(z = {E._exact_decimal(Fraction(u) / comp.pm_per_unit)} {comp.length_unit} and "
                    f"{E._exact_decimal(Fraction(w) / comp.pm_per_unit)} {comp.length_unit})", path)


def _check_clearance(A) -> None:
    """The contract's below-tolerance refusal for the curved pieces: the gap between a circle and a side
    of its slabs or the domain, between two circles, between ring levels of a sampled side, and between
    a sphere and a face, a cylinder or another sphere, below ``MESHER_RELATIVE_TOLERANCE`` of the
    component's diagonal (distances in floats, far finer than the tolerance), naming the later feature."""
    comp, dom = A.comp, A.comp.domain
    diag = math.sqrt(sum(float(dom[f"{a}max"] - dom[f"{a}min"]) ** 2 for a in "xyz"))
    tol = MESHER_RELATIVE_TOLERANCE * diag
    found = []                                         # (gap pm, feature index)
    for c in A.cyls:
        for a, lo, hi, cc in (("x", dom["xmin"], dom["xmax"], c.cx), ("y", dom["ymin"], dom["ymax"], c.cy)):
            found += [(float(cc - lo - c.r), c.i), (float(hi - cc - c.r), c.i)]
        slabs = set(c.slabs) | {c.slabs.start - 1, c.slabs.stop}
        for k in A.rc.curves:
            if k.left is None or k.right is None:
                continue
            if not any(0 <= s < A.nslab and A.owner(k.left, s).key != A.owner(k.right, s).key for s in slabs):
                continue
            (ax, ay), (bx, by) = A.V[k.a], A.V[k.b]
            px = min(max(c.cx, min(ax, bx)), max(ax, bx))
            py = min(max(c.cy, min(ay, by)), max(ay, by))
            near = math.hypot(float(px - c.cx), float(py - c.cy))
            far = max(math.hypot(float(ax - c.cx), float(ay - c.cy)), math.hypot(float(bx - c.cx), float(by - c.cy)))
            part = A._curve_part(k, None)
            found.append((near - c.r if near > c.r else c.r - far, max(c.i, A.P[part[0]].feature_index if part else -1)))
    for j, b in enumerate(A.cyls):
        for a in A.cyls[:j]:
            if max(a.z0, b.z0) > min(a.z1, b.z1):
                continue
            d = math.hypot(float(a.cx - b.cx), float(a.cy - b.cy))
            if d == 0 and a.r == b.r:
                continue
            gap = d - (a.r + b.r) if d > a.r + b.r else abs(a.r - b.r) - d
            found.append((gap, max(a.i, b.i)))
    for run in getattr(A, "pieces_runs", []):
        for u, w in zip(run[1], run[1][1:]):
            found.append((float(w - u), run[0]))
    for sp in A.sphs:
        (cx, cy, cz), r = sp.c, sp.r
        for a, v in zip("xyz", sp.c):
            found += [(float(v - dom[f"{a}min"] - r), sp.i), (float(dom[f"{a}max"] - v - r), sp.i)]
        for face in A.cx0.faces:
            found.append((_point_face_distance(sp.c, face) - r, sp.i))
        for c in A.cyls:
            rho = math.hypot(float(cx - c.cx), float(cy - c.cy))
            if c.z0 < cz < c.z1 and rho < c.r:
                gap = min(c.r - rho, cz - c.z0, c.z1 - cz) - r
            else:
                gap = math.hypot(max(rho - c.r, 0.0), max(c.z0 - cz, cz - c.z1, 0)) - r
            found.append((float(gap), max(sp.i, c.i)))
        for t in A.sphs:
            if t.i < sp.i:
                d = math.dist([float(v) for v in sp.c], [float(v) for v in t.c])
                found.append((d - (sp.r + t.r) if d > sp.r + t.r else abs(sp.r - t.r) - d, sp.i))
    small = [(g, i) for g, i in found if g < tol]
    if small:
        g, i = min(small)
        size = int(round(g)) if abs(g - round(g)) < 1e-9 * max(1.0, abs(g)) else float(f"{g:.4g}")
        raise small_feature_error(f"geometry.components.{comp.name}", comp.features[i].name, size, g / diag,
                                  located=True)


def _point_face_distance(p, face) -> float:
    a = face.axis
    u, v = [b for b in range(3) if b != a]
    loops = [[(q[u], q[v]) for q in lp] for lp in face.loops]
    off = float(p[a] - face.coord)
    if E._inside_loops(p[u], p[v], loops):
        return abs(off)
    best = math.inf
    for lp in loops:
        for i in range(len(lp)):
            (x0, y0), (x1, y1) = lp[i], lp[(i + 1) % len(lp)]
            qx = min(max(p[u], min(x0, x1)), max(x0, x1))
            qy = min(max(p[v], min(y0, y1)), max(y0, y1))
            best = min(best, math.hypot(float(p[u] - qx), float(p[v] - qy)))
    return math.hypot(best, off)


# ----------------------------------------------------------------------------- prepare and mesh

def analyse(comp, opts):
    """The checks and the exact complex of a component with general cylinders and spheres."""
    A = _Analysis(comp, opts).run()
    cx = _build_complex(A)
    A.pieces_runs = [(c.i, sorted(lv)) for k, lv in A.ring_levels.items() for c in A.columns[k][:1]]
    return A, cx


def check(A, cx, comp) -> None:
    """The geometric checks ``build_mesh3d`` runs on a general curved component before the hand-off,
    in its order: something to mesh (not every cell void), rule H1 on the prisms and on the cylinder
    ends (distinct values that round to one double), the mesher tolerance between features, and
    pieces too small to mesh. ``(A, cx)`` is what ``analyse`` returns. Display calls it too, so the
    two refuse the same documents with the same code, path and words."""
    if not cx._meshed:
        raise GeometryError(f"component {comp.name!r} has nothing to mesh: every cell is void (material null)",
                            path=f"geometry.components.{comp.name}")
    E._check_rounding(A.cx0, comp)
    _check_rounding(A)
    _check_clearance(A)
    E._check_small_pieces(A.cx0, comp)


def prepare(comp, opts):
    """Everything before meshloom: ``(complex, hand-off, I-MESH-ESTIMATE)``."""
    from physmat.units import Diagnostic
    A, cx = analyse(comp, opts)
    check(A, cx, comp)
    E.need_meshloom(comp)                       # the hand-off samples the surfaces: no meshloom, a named refusal
    ho = _handoff(A, cx)
    from .mesh3d_estimate import mesh_seconds_text
    info = Diagnostic("I-MESH-ESTIMATE", f"geometry.components.{comp.name}",
                      f"about {ho.estimate:.0f} tetrahedra from the element sizes (T = 6.3 sum(V/s^3), s the element "
                      "size, smaller in thin layers and gaps); meshing takes " + mesh_seconds_text(ho.estimate))
    return cx, ho, info


def mesh(cx, comp, ho, info):
    """Mesh a prepared component: a ``geometry_engine3d.Mesh3DResult`` whose ``complex`` is the
    ``CurvedComplex3D``; ``facet_faces`` holds the mesh faces of each complex face and ``face_of_facet``
    is the identity."""
    import numpy as np
    import meshloom
    from galerkin.mesh3d import Mesh3D

    points = np.array(ho.points, dtype=np.float64)
    tags = [f"f{fi}" for fi in ho.face_of_facet]
    try:
        raw = meshloom.generate3d(points, ho.facets, h=ho.h, region_points=ho.region_points, facet_tags=tags,
                                  max_points=E.point_cap(ho.max_points), locked_facets=ho.locked)
    except meshloom.KernelUnavailable as exc:
        raise E.Mesh3DError(f"component {comp.name!r}: {exc}", cause=exc) from exc
    except ValueError as exc:
        raise E._meshloom_error(cx, comp, ho, points, exc) from exc
    names = list(raw["region_names"])
    nodes = np.asarray(raw["nodes"], dtype=np.float64)
    tets = np.asarray(raw["tetrahedra"], dtype=np.int64)
    regions = np.asarray(raw["regions"], dtype=np.int64)
    source = np.asarray(raw["node_source"], dtype=np.int64)
    nf = len(cx.faces)
    face_faces = [[] for _ in range(nf)]
    for t, faces in raw["boundary_faces"].items():
        face_faces[int(t[1:])].append(np.asarray(faces, dtype=np.int64).reshape(-1, 3))
    tri_face = {}
    for fi, loops in zip(ho.face_of_facet, ho.facets):
        if cx.faces[fi].kind != "plane":
            tri_face[frozenset(loops[0])] = fi
    planes: dict = {}
    for fi, loops in zip(ho.face_of_facet, ho.facets):
        f = cx.faces[fi]
        if f.kind == "plane":
            planes.setdefault((f.axis, _m(f.coord)), []).append((fi, loops))
    poly_cache: dict = {}
    interfaces = {}
    for (ia, ib), faces in raw["interfaces"].items():
        faces = np.asarray(faces, dtype=np.int64).reshape(-1, 3)
        na, nb = names[ia], names[ib]
        key = tuple(sorted((na, nb)))
        interfaces[key] = faces if key == (na, nb) else faces[:, [0, 2, 1]]
        for face in faces:
            src = frozenset(int(source[v]) for v in face)
            fi = tri_face.get(src)
            if fi is None:
                fi = _plane_face(ho, planes, poly_cache, nodes[face])
            face_faces[fi].append(face.reshape(1, 3))
    facet_faces = [np.concatenate(v) if v else np.zeros((0, 3), dtype=np.int64) for v in face_faces]
    tagged: dict = {}
    provenance: dict = {}
    for f in cx.faces:
        faces = facet_faces[f.index]
        if f.exterior:
            tagged.setdefault(f.tag, []).append(faces)
        for name in f.provenance:
            provenance.setdefault(name, []).append(faces)
    tagged = {t: np.concatenate(v) for t, v in sorted(tagged.items())}
    provenance = {n: np.concatenate(v) for n, v in sorted(provenance.items())}
    m = Mesh3D(nodes, tets, regions=regions, region_names=names, tagged_faces=tagged, interfaces=interfaces)
    m.provenance_faces = provenance
    result = E.Mesh3DResult(m, cx, provenance, {}, {}, facet_faces, list(range(nf)), ho.estimate, ho, raw)
    E.check_element_count(comp, len(m.tets), ho)           # E-MESH-COUNT, as on the prism route
    result.diagnostics.append(info)
    result.diagnostics.extend(_sampled(cx, comp, ho, provenance, nodes))
    from . import curved_volume
    parts = [("cylinder", f"{c.f.id}.side", c.i, (_m(c.cx), _m(c.cy)), _m(c.r)) for c in cx.analysis.cyls]
    parts += [("sphere", f"{s.f.id}.surface", s.i, tuple(_m(v) for v in s.c), _m(s.r)) for s in cx.analysis.sphs]
    result.diagnostics.extend(curved_volume.notes(comp, parts, provenance, nodes))
    from . import mesh3d_thin
    lo, hi = region_extents(cx)
    result.diagnostics.extend(mesh3d_thin.from_extents(lo, hi, comp, m))      # I-THIN-LAYER
    result.diagnostics.extend(E.sliver_warnings(raw, cx.analysis.opts))      # W-MESH-SLIVERS, aligned rings only
    return result


def region_extents(cx) -> tuple:
    """``(lo, hi)``: each meshed region's exact axis-aligned bounding box in pm, from its faces: planar
    loops (a circle loop by its disk), cylinder side pieces (centre +- r over their z range) and spheres
    (centre +- r)."""
    A = cx.analysis
    lo: dict = {}
    hi: dict = {}

    def grow(regions, a, b):
        for r in regions:
            p, q = lo.setdefault(r, list(a)), hi.setdefault(r, list(b))
            for k in range(3):
                p[k], q[k] = min(p[k], a[k]), max(q[k], b[k])

    for f in cx.faces:
        regions = {o.region for o in (f.minus, f.plus) if o is not None and not o.void}
        if not regions:
            continue
        if f.kind == "plane":
            for loop in f.loops:
                if isinstance(loop, tuple) and loop and loop[0] == "circle":
                    c = A.columns[loop[1]][0]
                    z = loop[2]
                    grow(regions, (c.cx - c.r, c.cy - c.r, z), (c.cx + c.r, c.cy + c.r, z))
                    continue
                for p in loop:
                    grow(regions, p, p)
        elif f.kind == "cylinder":
            c = A.columns[f.column][0]
            grow(regions, (c.cx - c.r, c.cy - c.r, f.z[0]), (c.cx + c.r, c.cy + c.r, f.z[1]))
        else:
            sp = next(t for t in A.sphs if t.i == f.sphere)
            grow(regions, tuple(sp.c[k] - sp.r for k in range(3)), tuple(sp.c[k] + sp.r for k in range(3)))
    return lo, hi


def _plane_face(ho, planes, cache, xyz) -> int:
    for a in range(3):
        if xyz[0][a] == xyz[1][a] == xyz[2][a]:
            cands = planes.get((a, float(xyz[0][a])), [])
            if len(cands) == 1:
                return cands[0][0]
            cen = [sum(Fraction(float(xyz[i][b])) for i in range(3)) / 3 for b in range(3)]
            u, v = [b for b in range(3) if b != a]
            for fi, loops in cands:
                poly = cache.get(id(loops))
                if poly is None:
                    poly = cache[id(loops)] = [[(Fraction(ho.points[i][u]), Fraction(ho.points[i][v])) for i in lp]
                                               for lp in loops]
                if E._inside_loops(cen[u], cen[v], poly):
                    return fi
    raise GeometryError("internal: an interface face of the mesh lies in no hand-off facet")


def _sampled(cx, comp, ho, provenance, nodes):
    """``I-SURFACE-SAMPLED`` of every sampled surface: provenance, kind, exact parameters, h_s, the sampler with
    meshloom's version, the sampling (m and the ring levels with the sagitta bound, or the frequency n) and
    the measured V5 deviation of the mesh nodes on it against the exact parameters."""
    import meshloom
    from physmat.units import Diagnostic
    A = cx.analysis
    version = f"meshloom {meshloom.__version__}, kernel {meshloom.kernel_version()}"
    out = []
    for c in A.cyls:
        part = f"{c.f.id}.side"
        runs = [run for run in ho.runs if any(cx.faces[fi].feature == c.i for fi in run["faces"])]
        if not runs:
            continue
        r = _m(c.r)
        desc = []
        for run in runs:
            m = run["segments"]
            why = "; h_s is s_p = min(h, 1.2 t) of a thin nested gap" if run.get("gap") else ""
            desc.append(f"h_s = {run['h']} pm; m = {m} points per ring; ring z levels "
                        f"{', '.join(str(z) for z in run['levels'])} pm ({len(run['out']['points']) // m} rings in the "
                        f"run); sagitta bound r(1 - cos(pi/m)) = {r * (1 - math.cos(math.pi / m)):.3e} m{why}")
        cxy = (Fraction(c.cx, PM_PER_M), Fraction(c.cy, PM_PER_M))
        worst = _v5(nodes, provenance.get(part), cxy, Fraction(c.r, PM_PER_M))
        out.append(Diagnostic("I-SURFACE-SAMPLED", _path(comp, c.i),
                              f"{part}: cylinder sampled by meshloom builder.cylinder_side ({version}); centre "
                              f"({c.cx}, {c.cy}) pm, r = {c.r} pm, z = {c.z0} to {c.z1} pm; {'; '.join(desc)}; "
                              + ("aligned rings (mesh.cylinder_rings), every side triangle parallel to the axis; "
                                 if A.opts.get("cylinder_rings") == "aligned" else "")
                              + f"measured V5 deviation {worst:.2e}"))
    for sp in A.sphs:
        sd = ho.spheres.get(sp.i)
        if sd is None:
            continue
        part = f"{sp.f.id}.surface"
        c = tuple(Fraction(v, PM_PER_M) for v in sp.c)
        worst = _v5(nodes, provenance.get(part), c, Fraction(sp.r, PM_PER_M))
        npts = len(sd["out"]["points"])
        out.append(Diagnostic("I-SURFACE-SAMPLED", _path(comp, sp.i),
                              f"{part}: sphere sampled by meshloom builder.sphere_patch ({version}); centre "
                              f"({sp.c[0]}, {sp.c[1]}, {sp.c[2]}) pm, r = {sp.r} pm; h_s = {sd['h']} pm; frequency "
                              f"n = {sd['frequency']} ({npts} points); measured V5 deviation {worst:.2e}"
                              f"{'; h_s is s_p = min(h, 1.2 t) of a thin nested gap' if sd.get('gap') else ''}"))
    return out


def _v5(nodes, faces, c, R) -> float:
    import numpy as np
    if faces is None or not len(faces):
        return 0.0
    norm = 2 * R * (Fraction(math.sqrt(float(sum(x * x for x in c)))) + R)
    worst = 0.0
    for v in np.unique(faces).tolist():
        p = [Fraction(float(x)) for x in nodes[v]]
        d2 = sum((p[k] - c[k]) ** 2 for k in range(len(c)))
        worst = max(worst, float(abs(d2 - R * R) / norm))
    return worst


def region_materials(comp) -> dict:
    """Region -> material of a component on this route (the non-void ones)."""
    out = {}
    bg = comp.background.get("material", E._MISSING)
    if bg is not None:
        out["background"] = bg
    for p in E._prisms(comp, lone_layers=False, skip=CURVED):
        if p.material is not None:
            out.setdefault(p.region, p.material)
    for f in comp.features:
        if f.type in CURVED and f.material is not None:
            out.setdefault(f.region, f.material)
    return out
