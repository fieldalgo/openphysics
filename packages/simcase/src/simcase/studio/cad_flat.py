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
4. **Moved nodes.** When none of these works, the nodes inside the body round every flat tetrahedron left are moved, once:
   round by round, each to where the worst tetrahedron it belongs to is best. The mesher can leave a node 1e-8 mm from
   a face, several in a row beside one long edge.
5. **Refilled hollow.** A tetrahedron still flat is taken out with the flat ones it touches and with those whose faces a new
   node inside does not see; the hollow is filled from that node. It needs no node inside the body, as where three flat
   ones lie side by side on a face.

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
#: nodes are moved in at most this many rounds, only those with a tetrahedron below ``SOUND`` (volume over longest edge
#: cubed), by these shares of the way to the middle of each tetrahedron round them and to the middle of those middles
ROUNDS, SOUND, SHARES = 12, 1e-3, tuple(0.5 ** i for i in range(8))
#: a hollow takes at most this many tetrahedra; its node is tried this far from the flat ones' middle to the middle of
#: each tetrahedron round them, and sees a face only when their tetrahedron has at least ``SEEN`` (volume over edge cubed)
MAX_HOLLOW, OUTWARD, SEEN = 60, (1, 0.5, 0.25, 0.1, 0.03), 1e-9
#: steps 4 and 5 are tried only while at most this many flat tetrahedra are left (three public meshes had 3 to 22): their
#: time grows with that number, and a mesh with more is refused as before rather than stopped by the mesh's time limit
MAX_LEFT = 200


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

    def middle(self, nodes):
        nodes = sorted(nodes)
        return [math.fsum(self.x[v][i] for v in nodes) / len(nodes) for i in range(3)]

    def settle(self, inside, flat):
        """Moves the nodes for which ``inside`` holds in and next to the cells ``flat`` (positions), step 4."""
        own = sorted({v for i in flat for v in self.cells[i]})
        near = {w for v in own for i in self.at[v] for w in self.cells[i]} - set(own)
        nodes = [v for v in own + sorted(near) if inside(v)]

        def worst(v, floor=-math.inf):
            """The smallest ratio round ``v``, or None once one is not above ``floor``."""
            least = math.inf
            for i in self.at[v]:
                least = min(least, self.ratio(self.cells[i]))
                if least <= floor:
                    return None
            return least

        for _ in range(ROUNDS):
            moved = False
            for v in nodes:
                now, place = worst(v), self.x[v]
                if now > SOUND:
                    continue
                best = (now, place)
                aims = [self.middle(self.cells[i]) for i in sorted(self.at[v])]
                aims.append([math.fsum(a[k] for a in aims) / len(aims) for k in range(3)])
                for aim in aims:
                    for share in SHARES:
                        self.x[v] = tuple(place[k] + share * (aim[k] - place[k]) for k in range(3))
                        found = worst(v, best[0])
                        if found is not None:
                            best = (found, self.x[v])
                self.x[v] = best[1]
                moved = moved or best[1] != place
            if not moved:
                return

    def sides(self, i):
        """The faces of cell ``i``, each wound so that the cell's other node makes a positive tetrahedron with it."""
        a, b, c, d = self.cells[i]
        return (b, d, c), (a, c, d), (a, d, b), (a, b, c)

    def across(self, face, i):
        """The other cell on a face of cell ``i``, or None."""
        return next((k for k in self.at[face[0]] & self.at[face[1]] & self.at[face[2]] if k != i), None)

    def hollow(self, i, facets, is_flat):
        """``(smallest ratio, cells taken out, point, cells)`` of the best refilled hollow round the flat cell ``i``, or
        None (step 5). In ``cells`` the new node is None. ``facets``: the triangles on facets, sorted."""
        region, core = self.regions[i], [i]
        for j in core:
            for face in self.sides(j):
                k = self.across(face, j)
                if k is not None and k not in core and tuple(sorted(face)) not in facets and is_flat(self.cells[k], region):
                    core.append(k)
        nodes = sorted({v for j in core for v in self.cells[j]})
        start, new, best = self.middle(nodes), len(self.x), None
        for q in sorted({k for v in nodes for k in self.at[v] if self.regions[k] == region} - set(core)):
            goal = self.middle(self.cells[q])
            for out in OUTWARD:
                self.x.append(tuple(start[k] + out * (goal[k] - start[k]) for k in range(3)))
                found = self._seen_from(new, core, facets, region)
                if found is not None:
                    taken, faces = found
                    cells = [(*f, new) for f in faces]
                    worst = min(self.ratio(c) for c in cells)
                    if (best is None or worst > best[0]) and not any(is_flat(c, region) for c in cells):
                        volume = [math.fsum(volume6(*(self.x[v] for v in c)) for c in some)
                                  for some in (cells, [self.cells[j] for j in taken])]
                        if abs(volume[0] - volume[1]) <= 1e-9 * volume[1]:
                            best = (worst, taken, self.x[new], [(*f, None) for f in faces])
                self.x.pop()
        return best

    def _seen_from(self, new, core, facets, region):
        """The cells to take out so that node ``new`` sees every face left round them, and those faces; or None."""
        taken = set(core)
        while len(taken) <= MAX_HOLLOW:
            faces, more = [], set()
            for j in sorted(taken):
                for face in self.sides(j):
                    k = self.across(face, j)
                    on_facet = tuple(sorted(face)) in facets
                    if k in taken and not on_facet:
                        continue
                    if self.ratio((*face, new)) >= SEEN:
                        faces.append(face)
                    elif on_facet or k is None or self.regions[k] != region:
                        return None
                    else:
                        more.add(k)
            if not more:
                kept = {v for f in faces for v in f}
                # a node of the hollow on none of its faces would be left without a tetrahedron
                return (sorted(taken), faces) if all(set(self.cells[j]) <= kept for j in taken) else None
            taken |= more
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
    ones after them; ``counts`` is ``{"flips", "nodes"}``, the edge removals made and the nodes added. Only where steps 1
    to 3 cannot take a flat tetrahedron out are given nodes moved, and then only nodes on no facet; ``counts`` then has
    ``"moved"``, how many, too."""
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
    facets, settled = {tuple(sorted(f)) for f in facet_faces}, False

    def last_resort(i):
        """Steps 4 and 5 for the flat cell ``i``: whether it is gone."""
        nonlocal added, settled
        if not settled and sum(mesh.cells[k] is not None for k in [i, *todo]) > MAX_LEFT:
            return False
        if not settled:
            settled = True
            on_facet = {v for f in facet_faces for v in f}
            # nor may a node move that is on a triangle with one tetrahedron, facet or not
            mesh.settle(lambda v: v not in on_facet and all(mesh.across(f, k) is not None for k in mesh.at[v]
                                                            for f in mesh.sides(k) if v in f),
                        [k for k in [i, *todo] if mesh.cells[k] is not None])
            if not is_flat(mesh.cells[i], mesh.regions[i]):
                return True
        found = mesh.hollow(i, facets, is_flat) if added < budget else None
        if found is None:
            return False
        region, point = mesh.regions[i], len(mesh.x)
        mesh.x.append(found[2])
        mesh.at.append(set())
        added += 1
        for j in found[1]:
            mesh.drop(j)
        for c in found[3]:
            mesh.add(tuple(point if v is None else v for v in c), region)
        return True

    while todo:
        i = todo.pop(0)
        if mesh.cells[i] is None or settled and not is_flat(mesh.cells[i], mesh.regions[i]):
            continue
        cell = mesh.cells[i]
        hit = mesh.crossing(cell)
        free = [e for e in hit[:2] if tuple(sorted(e)) not in fixed] if hit is not None and added < budget else []
        if not free:
            if not last_resort(i):
                return None
            continue
        point = len(mesh.x)
        if len(free) == 1:
            found = mesh.star(*free[0], cell)
            if found is None:
                if not last_resort(i):
                    return None
                continue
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
    moved = sum(tuple(p) != q for p, q in zip(nodes, mesh.x))
    counts = dict(flips=flips, nodes=added, **({"moved": moved} if moved else {}))
    kept = [i for i, c in enumerate(mesh.cells) if c is not None]
    return mesh.x, [mesh.cells[i] for i in kept], [mesh.regions[i] for i in kept], counts
