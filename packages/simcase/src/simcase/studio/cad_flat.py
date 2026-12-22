# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Removes the flat tetrahedra of a volume mesh that would be refused for them (cad_document_v9.md section 7).

A mesher can leave tetrahedra whose four nodes lie in one plane, most often in a layer much thinner than the element
size, whose two faces carry the same sample points. Such a tetrahedron has no volume, and the mesh is refused as
``sliver``. ``remove`` is called on such a mesh only, so a mesh that passes is never touched. For each flat
tetrahedron, in a fixed order:

1. **Edge removal.** The tetrahedra round one of its edges are replaced by the best other set on the same nodes.
2. **Crossing node.** When no edge removal works and its nodes form a convex quadrilateral, a node goes where the two
   diagonals cross. Every tetrahedron round either diagonal is cut in two there, and the flat one is dropped.
3. **Inner node.** When one of the diagonals lies on a facet, it must stay. The tetrahedra round the other one are
   replaced by the tetrahedra from a node inside them to each of their outer triangles. Such a node exists
   whenever the others round it have volume: any point of that diagonal, moved off the flat one's plane into them.

No edge on a facet (a body's face or a contact) is ever removed or cut, so faces, contacts, their areas and names, and the
body of every point stay as they were. The result is only a proposal: the caller runs all its checks on it again.

Decisions use Python floats in explicit formulas and a sorted order, not LAPACK, so that they do not depend on the
platform's libraries.
"""
import itertools
import math

#: an edge with more tetrahedra round it than this is not removed (the count of triangulations grows fast)
MAX_RING = 8
#: at most this many removals and nodes per flat tetrahedron the mesher left; past it the mesh is refused as before
MAX_STEPS = 8
#: where an inner node is tried: this far along the free diagonal, then this far on toward the middle of the ring (down to 1/500)
ALONG = (0.5, 0.375, 0.625, 0.25, 0.75)
INWARD = tuple(0.5 * 0.75 ** i for i in range(20))


def volume6(p, q, r, s):
    """Six times the signed volume of the tetrahedron ``p q r s``."""
    ax, ay, az = q[0] - p[0], q[1] - p[1], q[2] - p[2]
    bx, by, bz = r[0] - p[0], r[1] - p[1], r[2] - p[2]
    cx, cy, cz = s[0] - p[0], s[1] - p[1], s[2] - p[2]
    return ax * (by * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by * cx)


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _polygon_triangulations(n):
    """Every triangulation of a convex polygon of ``n`` corners, as triples of corner positions."""
    def between(i, j):
        if j - i < 2:
            return [[]]
        return [a + b + [(i, k, j)] for k in range(i + 1, j) for a in between(i, k) for b in between(k, j)]
    return between(0, n - 1)


class _Mesh:
    def __init__(self, nodes, cells, regions, facet_edges):
        self.x = [tuple(p) for p in nodes]
        self.cells = [tuple(c) for c in cells]         # None: removed
        self.regions = list(regions)
        self.fixed = facet_edges
        self.at = [set() for _ in self.x]
        for i, c in enumerate(self.cells):
            for v in c:
                self.at[v].add(i)

    def ratio(self, cell):
        """The signed volume over the cube of the longest edge."""
        p = [self.x[v] for v in cell]
        longest2 = max(_dot(d, d) for d in (_sub(a, b) for a, b in itertools.combinations(p, 2)))
        return volume6(*p) / (6.0 * longest2 * math.sqrt(longest2))

    def ring(self, a, b):
        return sorted(self.at[a] & self.at[b])

    def drop(self, i):
        for v in self.cells[i]:
            self.at[v].discard(i)
        self.cells[i] = None

    def add(self, cell, region):
        self.cells.append(cell)
        self.regions.append(region)
        for v in cell:
            self.at[v].add(len(self.cells) - 1)
        return len(self.cells) - 1

    def removal(self, a, b):
        """The best replacement of the tetrahedra round the edge ``a b``: ``(smallest ratio, ring, cells)`` or None."""
        ring = self.ring(a, b)
        if not 3 <= len(ring) <= MAX_RING or len({self.regions[i] for i in ring}) != 1:
            return None
        # each tetrahedron as (p, q, a, b) of positive orientation: the edges p -> q chain into one loop
        after = {}
        for i in ring:
            c = self.cells[i]
            p, q = (v for v in c if v not in (a, b))
            order = [c.index(v) for v in (p, q, a, b)]
            swaps = sum(order[i] > order[j] for i, j in itertools.combinations(range(4), 2))
            if swaps % 2:
                p, q = q, p
            if p in after:
                return None
            after[p] = q
        loop = [min(after)]
        while after.get(loop[-1]) not in (None, loop[0]):
            loop.append(after[loop[-1]])
            if len(loop) > len(ring):
                return None
        if after.get(loop[-1]) != loop[0] or len(loop) != len(ring):
            return None
        best = None
        for triangles in _polygon_triangulations(len(loop)):
            # with the loop turning positively about a -> b, (i, j, k, b) and (i, k, j, a) are positive
            cells = [c for i, j, k in triangles for c in ((loop[i], loop[j], loop[k], b), (loop[i], loop[k], loop[j], a))]
            worst = min(self.ratio(c) for c in cells)
            if best is None or worst > best[0]:
                best = (worst, ring, cells)
        return best

    def crossing(self, cell):
        """``(edge, edge, point)`` where the diagonals of a flat cell's quadrilateral cross inside both, or None."""
        for (a, b), (c, d) in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
            p, q, r, s = (self.x[cell[i]] for i in (a, b, c, d))
            u, v, w = _sub(q, p), _sub(s, r), _sub(p, r)
            uu, uv, vv, uw, vw = _dot(u, u), _dot(u, v), _dot(v, v), _dot(u, w), _dot(v, w)
            det = uu * vv - uv * uv
            if not det > 1e-12 * uu * vv:
                continue
            t, z = (uv * vw - vv * uw) / det, (uu * vw - uv * uw) / det
            if 1e-6 < t < 1 - 1e-6 and 1e-6 < z < 1 - 1e-6:
                return (cell[a], cell[b]), (cell[c], cell[d]), tuple(p[i] + t * u[i] for i in range(3))
        return None

    def star(self, a, b, flat_cell):
        """The best inner node for the tetrahedra round the edge ``a b``: ``(smallest ratio, ring, point, cells)`` or None.

        In ``cells`` the new node is None. The other two nodes of ``flat_cell`` are left out of the ring's middle, which
        then lies on the side of its plane where the ring's volume is. A flat cell may have no volume at all, hence no
        orientation: its two new cells take theirs from the new node, and the ring's volume must stay what it was."""
        ring = self.ring(a, b)
        if len({self.regions[i] for i in ring}) != 1:
            return None
        inner = sorted({v for i in ring for v in self.cells[i]} - set(flat_cell))
        if not inner:
            return None
        middle = [math.fsum(self.x[v][i] for v in inner) / len(inner) for i in range(3)]
        cells = [tuple(None if v == end else v for v in self.cells[i]) for i in ring for end in (a, b)]
        turned = [(c[1], c[0], c[2], c[3]) if set(flat_cell) >= set(c) - {None} else c for c in cells]
        filled = math.fsum(volume6(*(self.x[v] for v in self.cells[i])) for i in ring)
        p, d = self.x[a], _sub(self.x[b], self.x[a])
        best = None
        for along in ALONG:
            foot = [p[i] + along * d[i] for i in range(3)]
            for inward in INWARD:
                self.x.append(tuple(foot[i] + inward * (middle[i] - foot[i]) for i in range(3)))
                new = len(self.x) - 1
                for tried in (cells, turned):
                    placed = [[new if v is None else v for v in c] for c in tried]
                    worst = min(self.ratio(c) for c in placed)
                    if worst > 0 and (best is None or worst > best[0]):
                        if abs(math.fsum(volume6(*(self.x[v] for v in c)) for c in placed) - filled) <= 1e-9 * filled:
                            best = (worst, ring, self.x[new], tried)
                self.x.pop()
        return best


def remove(nodes, cells, regions, facet_faces, flat):
    """The mesh without the tetrahedra for which ``flat`` holds, or None when some cannot be removed.

    ``nodes`` (N, 3), ``cells`` (T, 4) of positive orientation, ``regions`` (T,) and ``facet_faces`` (every triangle on a
    facet) are lists of Python numbers; ``flat(points, region)`` tells for the four points of a tetrahedron whether the
    caller would refuse it. Returns ``(nodes, cells, regions, counts)``: the given nodes first and unchanged, the added
    ones after them; ``counts`` is ``{"flips", "nodes"}``, the edge removals made and the nodes added."""
    fixed = {e for f in facet_faces for e in itertools.combinations(sorted(f), 2)}
    mesh = _Mesh(nodes, cells, regions, fixed)
    is_flat = lambda cell, region: flat([mesh.x[v] for v in cell], region)
    todo = [i for i, c in enumerate(mesh.cells) if is_flat(c, mesh.regions[i])]
    flips = added = 0
    budget = MAX_STEPS * len(todo)

    def remove_edge(i):
        best = None
        for edge in itertools.combinations(sorted(mesh.cells[i]), 2):
            if edge in fixed:
                continue
            found = mesh.removal(*edge)
            if found and (best is None or found[0] > best[0]) and not any(is_flat(c, mesh.regions[i]) for c in found[2]):
                best = found
        if best is None:
            return False
        region = mesh.regions[i]
        for j in best[1]:
            mesh.drop(j)
        for c in best[2]:
            mesh.add(c, region)
        return True

    # edge removals first, until none works: one can make room for another
    moved = True
    while moved:
        moved = False
        for i in todo:
            if mesh.cells[i] is not None and flips < budget and remove_edge(i):
                flips += 1
                moved = True
    while todo:
        i = todo.pop(0)
        if mesh.cells[i] is None:
            continue
        cell = mesh.cells[i]
        hit = mesh.crossing(cell)
        if hit is None or added >= budget:
            return None
        free = [e for e in hit[:2] if tuple(sorted(e)) not in fixed]
        if not free:
            return None
        point = len(mesh.x)
        if len(free) == 1:
            found = mesh.star(*free[0], cell)
            if found is None:
                return None
            region = mesh.regions[i]
            mesh.x.append(found[2])
            mesh.at.append(set())
            added += 1
            for j in found[1]:
                mesh.drop(j)
            for c in found[3]:
                k = mesh.add(tuple(point if v is None else v for v in c), region)
                if is_flat(mesh.cells[k], region):
                    return None
            continue
        mesh.x.append(hit[2])
        mesh.at.append(set())
        added += 1
        cuts = [(j, e) for e in hit[:2] for j in mesh.ring(*e) if j != i]
        mesh.drop(i)
        for j, edge in cuts:
            old, region = mesh.cells[j], mesh.regions[j]
            mesh.drop(j)
            for end in edge:
                k = mesh.add(tuple(point if v == end else v for v in old), region)
                if is_flat(mesh.cells[k], region):
                    todo.append(k)
    kept = [i for i, c in enumerate(mesh.cells) if c is not None]
    return mesh.x, [mesh.cells[i] for i in kept], [mesh.regions[i] for i in kept], dict(flips=flips, nodes=added)
