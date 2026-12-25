# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Bodies of one tetrahedral mesh that share no nodes: which of them touch, and which lie inside each other (for ``simcase.mesh_file``)."""

from __future__ import annotations

import numpy as np

#: faces of two bodies touch when they are nearer than this part of the longer edge of the two (a cylinder of 12 sides in a bore: 0.065)
TOUCH = 0.1
#: and when their outward normals are opposed by more than this
OPPOSED = -0.5
#: a point is on a surface, or beside a triangle, below this part of an edge
SMALL = 1e-6


def _pairs(point, reach, centre, size):
    """Blocks of index pairs (i, j) with ``|point[i] - centre[j]| <= reach[i] + size[j]`` or a little more; sizes of like magnitude are searched together,
    so that a few large ones do not make every search wide."""
    from scipy.spatial import cKDTree
    if not len(point) or not len(centre):
        return
    level = np.floor(np.log2(np.maximum(size, 1e-300))).astype(int)
    for value in np.unique(level):
        those = np.flatnonzero(level == value)
        tree, wide = cKDTree(centre[those]), float(size[those].max())
        for part in np.array_split(np.arange(len(point)), max(1, len(point) // 20000)):
            near = tree.query_ball_point(point[part], wide + reach[part])
            count = np.fromiter(map(len, near), dtype=np.int64, count=len(near))
            if count.sum():
                yield np.repeat(part, count), those[np.concatenate([np.asarray(n, dtype=np.int64) for n in near if n])]


def _distance(point, triangle):
    """The distance of each point from its triangle (Ericson's closest point, for many at once), and from the triangle's plane."""
    a, b, c = triangle[:, 0], triangle[:, 1], triangle[:, 2]
    ab, ac, n = b - a, c - a, np.cross(b - a, c - a)
    size = np.maximum(np.einsum("ij,ij->i", n, n), 1e-300)
    ap = point - a
    v = np.einsum("ij,ij->i", np.cross(ap, ac), n) / size
    w = np.einsum("ij,ij->i", np.cross(ab, ap), n) / size
    inside = (v >= 0) & (w >= 0) & (v + w <= 1)
    plane = np.abs(np.einsum("ij,ij->i", ap, n)) / np.sqrt(size)
    best = np.where(inside, plane, np.inf)
    for p, q in ((a, b), (b, c), (c, a)):
        d = q - p
        t = np.clip(np.einsum("ij,ij->i", point - p, d) / np.maximum(np.einsum("ij,ij->i", d, d), 1e-300), 0, 1)
        best = np.minimum(best, np.linalg.norm(point - p - t[:, None] * d, axis=1))
    return best, plane


class Bodies:
    """The bodies of a mesh by shared nodes, and the triangles of their skins."""

    def __init__(self, nodes, tets, skin, owner):
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        rows = np.repeat(tets[:, :1], 3, axis=1).ravel()
        self.count, self.label = connected_components(
            coo_matrix((np.ones(len(rows)), (rows, tets[:, 1:].ravel())), shape=(len(nodes), len(nodes))), directed=False)
        if self.count < 2:
            return
        self.nodes, self.tets, self.skin, self.owner = nodes, tets, skin, owner
        self.corner = nodes[skin]
        self.body, self.centre = self.label[skin[:, 0]], self.corner.mean(axis=1)
        normal = np.cross(self.corner[:, 1] - self.corner[:, 0], self.corner[:, 2] - self.corner[:, 0])
        self.area = np.linalg.norm(normal, axis=1) / 2
        self.normal = normal / np.maximum(2 * self.area, 1e-300)[:, None]
        self.edge = np.linalg.norm(self.corner - np.roll(self.corner, 1, axis=1), axis=2).max(axis=1)
        self.reach = np.linalg.norm(self.corner - self.centre[:, None], axis=2).max(axis=1)

    # -- touching

    def touching(self, region, names) -> list:
        """The pairs whose faces lie on each other: [{"regions", "triangles", "area", "largest_gap"}]. Each triangle is tested at its centre and at three points
        near its corners, which must lie over the other triangle, so that bodies that share only an edge do not count."""
        if self.count < 2:
            return []
        found = {}
        for place in range(4):
            point = self.centre if place == 3 else self.centre + 0.9 * (self.corner[:, place] - self.centre)
            for one, two in _pairs(point, TOUCH * self.edge, self.centre, self.reach * (1 + 2 * TOUCH)):
                keep = self.body[one] != self.body[two]
                one, two = one[keep], two[keep]
                keep = np.einsum("ij,ij->i", self.normal[one], self.normal[two]) < OPPOSED
                one, two = one[keep], two[keep]
                if not len(one):
                    continue
                gap, plane = _distance(point[one], self.corner[two])
                longer = np.maximum(self.edge[one], self.edge[two])
                keep = gap <= TOUCH * longer
                if place < 3:
                    keep &= np.sqrt(np.maximum(gap ** 2 - plane ** 2, 0)) <= SMALL * longer
                for i, j, g in zip(one[keep].tolist(), two[keep].tolist(), gap[keep].tolist()):
                    a, b = self.body[i], self.body[j]
                    pair = found.setdefault((min(a, b), max(a, b)), {"names": set(), "gaps": {}})
                    pair["names"].update((names[region[self.owner[i]]], names[region[self.owner[j]]]))
                    pair["gaps"][i, place] = min(pair["gaps"].get((i, place), np.inf), g)
        out = []
        for (a, _b), pair in sorted(found.items()):
            side = [0.0, 0.0]
            for i, _place in pair["gaps"]:                       # each of the four points stands for a quarter of its triangle
                side[int(self.body[i] != a)] += float(self.area[i]) / 4
            out.append({"regions": sorted(pair["names"]), "triangles": len({i for i, _ in pair["gaps"]}), "area": max(side),
                        "largest_gap": max(pair["gaps"].values())})
        return out

    # -- lying inside each other

    def _inside(self, point, own, other=True):
        """Index pairs (point, tetrahedron that holds it, its surface included) with the tetrahedra of the bodies other than ``own``, or of ``own`` itself."""
        corner = self.nodes[self.tets]
        centre = corner.mean(axis=1)
        body = self.label[self.tets[:, 0]]
        size = np.linalg.norm(corner - centre[:, None], axis=2).max(axis=1)
        near = np.zeros(len(self.tets), dtype=bool)              # only the elements within the box of the points
        near[np.all((corner.max(axis=1) >= point.min(axis=0)) & (corner.min(axis=1) <= point.max(axis=0)), axis=1)] = True
        those = np.flatnonzero(near)
        out = []
        for i, j in _pairs(point, np.zeros(len(point)), centre[those], size[those]):
            j = those[j]
            keep = ((own[i] != body[j]) == other) & np.all((corner[j].min(axis=1) <= point[i]) & (point[i] <= corner[j].max(axis=1)), axis=1)
            i, j = i[keep], j[keep]
            if len(i):
                a = corner[j, 0]
                part = np.linalg.solve(np.stack([corner[j, k] - a for k in (1, 2, 3)], axis=2), (point[i] - a)[:, :, None])[:, :, 0]
                keep = np.all(part >= -1e-9, axis=1) & (part.sum(axis=1) <= 1 + 1e-9)
                out.append(np.stack([i[keep], j[keep]], axis=1))
        return np.concatenate(out) if out else np.empty((0, 2), dtype=np.int64)

    def _chords(self):
        """``(points, edges)``: the middles of the pieces into which the surfaces of other bodies cut the edges of the skin. They find a rod through a
        plate that has no node inside the plate."""
        a, b = self.nodes[self.edges[:, 0]], self.nodes[self.edges[:, 1]]
        own, cuts = self.label[self.edges[:, 0]], {}
        for one, two in _pairs((a + b) / 2, np.linalg.norm(b - a, axis=1) / 2, self.centre, self.reach):
            keep = own[one] != self.body[two]
            one, two = one[keep], two[keep]
            p, d, t = a[one], b[one] - a[one], self.corner[two]
            down = np.einsum("ij,ij->i", d, self.normal[two])
            with np.errstate(divide="ignore", invalid="ignore"):
                along = np.einsum("ij,ij->i", t[:, 0] - p, self.normal[two]) / down
            keep = (along > 0) & (along < 1)
            one, two, along = one[keep], two[keep], along[keep]
            if len(one):
                gap, _plane = _distance(a[one] + along[:, None] * (b[one] - a[one]), self.corner[two])
                keep = gap <= SMALL * self.edge[two]
                for i, s in zip(one[keep].tolist(), along[keep].tolist()):
                    cuts.setdefault(i, []).append(s)
        edge, middle = [], []
        for i, places in cuts.items():
            places = [0.0, *sorted(places), 1.0]
            for s, t in zip(places[:-1], places[1:]):
                if t - s > SMALL:
                    edge.append(i)
                    middle.append((s + t) / 2)
        edge, middle = np.array(edge, dtype=np.int64), np.array(middle)
        return a[edge] + middle[:, None] * (b[edge] - a[edge]), edge

    def overlapping(self, region, names) -> list:
        """The pairs of bodies that lie inside each other: [{"regions", "at"}], ``at`` a point where the material is there twice.

        A shaft in a bore, both drawn as polygons, cuts into the hub by as much as the sides are flat. Such a point is left to ``touching``: within the touching
        distance of it lie a surface of each body that face each other, and beyond the other body's surface the point's own body goes on."""
        if self.count < 2:
            return []
        triangles = np.arange(len(self.skin))
        sides = np.sort(np.concatenate([self.skin[:, [0, 1]], self.skin[:, [1, 2]], self.skin[:, [2, 0]]]), axis=1)
        self.edges, of = np.unique(sides, axis=0, return_inverse=True)
        used, node = np.unique(self.skin, return_inverse=True)
        chord, edge = self._chords()
        inner = self.nodes[self.tets[self.owner]].mean(axis=1)
        point = np.concatenate([self.nodes[used], chord, inner])
        own = np.concatenate([self.label[used], self.label[self.edges[edge, 0]] if len(edge) else np.empty(0, dtype=int), self.body])
        # the surfaces to which a point belongs, as rows (point, triangle)
        of = of.ravel()
        by_edge = np.argsort(of, kind="stable")
        first = np.searchsorted(of[by_edge], edge)
        count = np.searchsorted(of[by_edge], edge, side="right") - first
        rows = np.concatenate([by_edge[f:f + c] for f, c in zip(first, count)]) if len(edge) else np.empty(0, dtype=np.int64)
        point_of = np.concatenate([node.ravel(), len(used) + np.repeat(np.arange(len(edge)), count), len(used) + len(edge) + triangles])
        triangle_of = np.concatenate([np.repeat(triangles, 3), np.tile(triangles, 3)[rows], triangles])
        held = self._inside(point, own)
        if not len(held):
            return []
        # one entry for each point and each body that holds it
        body = self.label[self.tets[held[:, 1], 0]]
        entry, at = np.unique(np.stack([held[:, 0], body], axis=1), axis=0, return_index=True)
        place, other, element = entry[:, 0], entry[:, 1], held[at, 1]
        order = np.argsort(point_of, kind="stable")
        starts = np.searchsorted(point_of[order], np.arange(len(point) + 1))
        longest = np.zeros(len(point))
        np.maximum.at(longest, point_of, self.edge[triangle_of])
        deep = np.ones(len(entry), dtype=bool)
        theirs, mine = {}, {}
        for i, j in _pairs(point[place], TOUCH * longest[place], self.centre, self.reach * (1 + 2 * TOUCH)):
            keep = (self.body[j] == other[i]) | (self.body[j] == own[place[i]])
            i, j = i[keep], j[keep]
            if not len(i):
                continue
            gap, plane = _distance(point[place[i]], self.corner[j])
            foreign = self.body[j] == other[i]
            deep[i[foreign & (gap <= SMALL * self.edge[j])]] = False   # on the surface, not in the body
            close = gap <= TOUCH * np.maximum(self.edge[j], longest[place[i]])
            for k, t, h, f in zip(i[close].tolist(), j[close].tolist(), plane[close].tolist(), foreign[close].tolist()):
                if f:
                    theirs.setdefault(k, []).append((t, h))
                else:
                    mine.setdefault(k, []).append(t)
        beyond, of_entry = [], []
        for k, near in theirs.items():
            if deep[k] and k in mine:
                facing = (self.normal[mine[k]] @ self.normal[[t for t, _h in near]].T).min(axis=0) < OPPOSED
                for (t, h), yes in zip(near, facing.tolist()):
                    if yes:
                        beyond.append(point[place[k]] + (h + 1e-3 * longest[place[k]]) * self.normal[t])
                        of_entry.append(k)
        if beyond:
            of_entry = np.array(of_entry)
            deep[of_entry[self._inside(np.array(beyond), own[place[of_entry]], other=False)[:, 0]]] = False
        found = {}
        for k in np.flatnonzero(deep).tolist():
            p = place[k]
            tet = self.owner[triangle_of[order[starts[p]]]]
            pair = tuple(sorted((int(own[p]), int(other[k]))))
            found.setdefault(pair, {"regions": sorted({names[region[tet]], names[region[element[k]]]}), "at": [float(v) for v in point[p]]})
        return [found[k] for k in sorted(found)]
