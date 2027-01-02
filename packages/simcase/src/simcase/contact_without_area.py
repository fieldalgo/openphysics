# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Conductors that meet along an edge or at a point only: a contact without an area for a current to pass.

Linear elements carry a current across the nodes that two cells share, whether or not they share a side. Where only an edge or a
point joins two conductors, that current depends on the mesh. ``find`` looks for such a contact in a mesh of four-node tetrahedra
or, in 2D, of triangles, whose sides are their edges and whose contacts are points; ``flag`` warns of those that carry a current
in a solved conduction, where a poor conductor may fill the space around them, and ``flag_history`` in one that goes through
times. Every kind that solves for a current asks here."""
from __future__ import annotations

import numpy as np

CODE = "W-CONTACT-WITHOUT-AREA"
#: a region that conducts less than the two that meet by more than this factor does not join them. Measured on two squares of
#: a checkerboard between two electrodes, whose exact conductance is sqrt(s1 s2) times the thickness: with 8 elements along a
#: square the current is 5.5 % too high at a factor of 10, 16 % at 20, 27 % at 30, 90 % at 100
RATIO = 20.0

#: a contact is told when more than this share of the current of the terminals it is joined with goes over it. Measured on a bar
#: with pads, or with a dead strip or a block, along its edge: at 0.7 % the bar's current is 0.2 to 0.3 % off, at 4 to 7 % by 0.2 to 3 %.
#: Insulators that touch in a void pass 1e-12 of it, and the answer is right
SHARE = 0.01
#: up to this share the currents are off by no more than the share itself, and the message says so. Measured on 40 bars of ``electric.steady3d``
#: with pads and bridges along their edges, each against the same mesh with the contact open
SMALL_SHARE = 0.10
#: a terminal with less than this share of the largest current is no measure for one: its faces carry the leak of an insulator
IDLE = 1e-6

_FACES = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]])
_EDGES = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]])
#: the three edges of each face, as numbers of ``_EDGES``
_FACE_EDGES = np.array([[3, 4, 5], [1, 2, 5], [0, 2, 4], [0, 1, 3]])
#: the corners of each side of a triangle
_SIDES = np.array([[1, 2], [0, 2], [0, 1]])


def _sums(at, weights, size):
    """(size,) the sums of ``weights``, which are complex for a current at one frequency, by the numbers ``at``."""
    if np.iscomplexobj(weights):
        return np.bincount(at, weights=weights.real, minlength=size) + 1j * np.bincount(at, weights=weights.imag, minlength=size)
    return np.bincount(at, weights=weights, minlength=size)


def _joined(size, left, right):
    """(size,) the group of each of ``size`` things, where ``left`` and ``right`` name pairs that belong together."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    links = (np.ones(left.size, dtype=np.int8), (left.ravel(), right.ravel()))
    return connected_components(coo_matrix(links, shape=(size, size)), directed=False)[1]


class Contacts:
    """The contacts of one mesh: of tetrahedra (``mesh.tets``) or triangles (``mesh.triangles``) with their regions. What a level
    of conductivities shows is kept, so that the times of a history ask once, and so are the slopes of the cells and their bodies."""

    def __init__(self, mesh):
        self.mesh, self.n = mesh, int(mesh.num_nodes)
        self.cells = np.sort(np.asarray(mesh.tets if hasattr(mesh, "tets") else mesh.triangles, dtype=np.int64), axis=1)
        self.corners = self.cells.shape[1]                                                # 4 of a tetrahedron, 3 of a triangle
        if self.corners == 4:
            faces = self.cells[:, _FACES].reshape(-1, 3)
            if self.n < 2_000_000:                          # one number to a face, which sorts twice as fast, in the same order
                keys = (faces[:, 2] * self.n + faces[:, 1]) * self.n + faces[:, 0]
                order = np.argsort(keys, kind="stable")
                keys = keys[order]
                same = np.flatnonzero(keys[1:] == keys[:-1])
            else:
                order = np.lexsort(faces.T)
                same = np.flatnonzero((faces[order[1:]] == faces[order[:-1]]).all(axis=1))
        else:
            sides = self.cells[:, _SIDES]
            keys = (sides[:, :, 0] * self.n + sides[:, :, 1]).ravel()
            order = np.argsort(keys, kind="stable")
            same = np.flatnonzero(keys[order[1:]] == keys[order[:-1]])
        self.first, self.second = order[same], order[same + 1]                            # side numbers, ``corners`` to a cell
        self._kept, self._sorted, self._bodies, self._slopes, self._level = {}, {}, {}, None, None
        self._ends = {}
        #: the sides of the terminals of a mesh of tetrahedra, as ``side_keys``, where they are known; otherwise a side whose corners all lie
        #: on terminals is taken for one, which in a body one cell thick can be a side between two of them
        self.terminal_sides = None

    def side_keys(self, faces):
        """(F,) one number for each of ``faces`` (F, 3), whatever the order of its nodes."""
        faces = np.sort(np.asarray(faces, dtype=np.int64).reshape(-1, 3), axis=1)
        return (faces[:, 2] * self.n + faces[:, 1]) * self.n + faces[:, 0]

    def at(self, joined=None, joining=None):
        """``[(keys, width, label, mine, broken, rows)]`` of what the cells ``joined`` leave open, which the cells ``joining`` may
        join; None is all of them. For the corners of the cells (``width`` 4 or 3) and the edges of tetrahedra (6): ``keys`` the
        node or edge of each (cell, its corner or edge) of the cells ``rows``, ``label`` the group it is joined with by sides that
        hold the same one, ``mine`` those that must be joined, sorted by key, and ``broken`` the places in ``mine`` where two
        neighbours hold one node or edge in two groups."""
        name = None if joined is None else (joined.tobytes(), joining.tobytes())
        if name not in self._kept:
            self._kept[name] = list(self._open(joined, joining))
        return self._kept[name]

    def _open(self, joined, joining):
        corners, first, second = self.corners, self.first, self.second
        if joining is not None:
            both = joining[first // corners] & joining[second // corners]
            first, second = first[both], second[both]
        if corners == 4:
            looks, rows = ((self.cells, _FACES), (self.cells[:, _EDGES[:, 0]] * self.n + self.cells[:, _EDGES[:, 1]], _FACE_EDGES)), None
        else:
            # around a node of a plane mesh the triangles make one fan less for every side that two of them share there: a second
            # fan is a contact, and only the triangles at such nodes are looked at
            fans = np.bincount((self.cells if joining is None else self.cells[joining]).ravel(), minlength=self.n) - np.bincount(
                self.cells[:, _SIDES].reshape(-1, 2)[first].ravel(), minlength=self.n)
            rows = np.flatnonzero((fans > 1)[self.cells].any(axis=1))
            if not len(rows):
                return
            place = np.full(len(self.cells), -1)
            place[rows] = np.arange(len(rows))
            inside = (place[first // 3] >= 0) & (place[second // 3] >= 0)
            first, second = (place[f[inside] // 3] * 3 + f[inside] % 3 for f in (first, second))
            looks = ((self.cells[rows], _SIDES),)
        rows = np.arange(len(self.cells)) if rows is None else rows
        for held, on_side in looks:
            width, keys = held.shape[1], held.ravel()
            left, right = ((f // corners * width)[:, None] + on_side[f % corners] for f in (first, second))
            label = _joined(len(keys), left, right)
            # the same for every level of a mesh of tetrahedra, whose cells are all looked at
            by = self._sorted.get(width)
            if by is None:
                by = np.argsort(keys, kind="stable")
                if corners == 4:
                    self._sorted[width] = by
            mine = by if joined is None else by[joined[rows[by // width]]]
            broken = np.flatnonzero((keys[mine[1:]] == keys[mine[:-1]]) & (label[mine[1:]] != label[mine[:-1]]))
            if len(broken):
                yield keys, width, label, mine, broken, rows

    def _bare(self, level, terminals, skip=None):
        """``(places, group, cell, node, name)`` of the groups of cells at the nodes of ``terminals`` that hold a cell which must be
        joined and have no side on a terminal: what they bring to the node passes an edge or a point. ``places`` are their
        (cell, corner), numbered as the corners of ``cells`` are, and ``group`` their groups; ``cell``, ``node`` and ``name``, of the
        terminal, are of each group. ``level`` and ``skip`` are those of ``levels`` and ``weight``."""
        on = {key: np.zeros(self.n, dtype=bool) for key in terminals}
        for key, nodes in terminals.items():
            on[key][np.ravel(nodes)] = True
        # a side between two boundaries that share a node may hold nodes of both
        taken = np.any(list(on.values()), axis=0) if on else np.zeros(self.n, dtype=bool)
        ends = taken.copy()
        if skip is not None:
            ends[np.asarray(skip, dtype=int)] = False
        joined, joining = level
        here = ends.tobytes()
        name = joined.tobytes(), joining.tobytes(), here
        if name in self._ends:
            return self._ends[name]
        corners, on_side = self.corners, _FACES if self.corners == 4 else _SIDES
        if here not in self._ends:                          # what the levels share: the cells at the terminals, and their sides
            rows = np.flatnonzero(ends[self.cells].any(axis=1))
            place = np.full(len(self.cells), -1)
            place[rows] = np.arange(len(rows))
            one, two = (place[f // corners] for f in (self.first, self.second))
            both = np.flatnonzero((one >= 0) & (two >= 0))
            one, two = one[both], two[both]
            left, right = (at[:, None] * corners + on_side[f[both] % corners] for at, f in ((one, self.first), (two, self.second)))
            alone = np.ones(len(rows) * corners, dtype=bool)
            for f in (self.first, self.second):
                at = place[f // corners]
                alone[(at * corners + f % corners)[at >= 0]] = False
            sides = np.flatnonzero(alone)
            held = self.cells[rows[sides // corners]][np.arange(len(sides))[:, None], on_side[sides % corners]]
            sides = sides[taken[held].all(axis=1) if self.terminal_sides is None else np.isin(self.side_keys(held), self.terminal_sides)]
            self._ends[here] = rows, one, two, left, right, (sides // corners)[:, None] * corners + on_side[sides % corners]
        rows, one, two, left, right, faces = self._ends[here]
        near = joining[rows]
        both = near[one] & near[two]
        label = _joined(len(rows) * corners, left[both], right[both])
        faced, good = (np.zeros(len(rows) * corners, dtype=bool) for _ in range(2))       # of each group
        faced[label[faces]] = True
        must = np.repeat(joined[rows], corners)
        good[label[must]] = True
        nodes = self.cells[rows].ravel()
        slots = np.flatnonzero(ends[nodes] & good[label] & ~faced[label])
        _, group = np.unique(label[slots], return_inverse=True)
        mine = np.flatnonzero(must[slots])
        first = mine[np.unique(group[mine], return_index=True)[1]]                       # a cell of each group that must be joined
        node = nodes[slots[first]]
        self._ends[name] = (rows[slots // corners] * corners + slots % corners, group, rows[slots[first] // corners], node,
                            [next(key for key, of in on.items() if of[v]) for v in node.tolist()])
        return self._ends[name]

    def place(self, key, width, one, other):
        """``(region, region, point)`` of the node or edge ``key`` that the cells ``one`` and ``other`` hold."""
        names = sorted(self.mesh.region_names[int(np.asarray(self.mesh.regions)[t])] for t in (one, other))
        nodes = [key] if width == self.corners else [key // self.n, key % self.n]
        return *names, np.asarray(self.mesh.nodes, dtype=float)[nodes].mean(axis=0)

    def levels(self, conductivity):
        """For each region's conductivity (its geometric mean, where it follows a temperature), the cells of the regions that
        conduct at least as well, and those of the regions within ``RATIO`` of it, which may join them."""
        if self._level is None or not np.array_equal(self._level[0], conductivity):
            self._level = np.array(conductivity), _levels(self.mesh, conductivity)
        return self._level[1]

    def _gradients(self):
        """``(cofactors, factor)``, kept: their product is the volume, or area, of each cell times the gradients of its corners
        after the first."""
        if self._slopes is None:
            p = np.asarray(self.mesh.nodes, dtype=float)[self.cells]
            s = p[:, 1:] - p[:, :1]
            # the gradients of the corners after the first are the cofactors over 6 V or 2 A, and that of the first balances them
            if self.corners == 4:
                size = np.linalg.det(s)
                cofactors = np.stack([np.cross(s[:, 1], s[:, 2]), np.cross(s[:, 2], s[:, 0]), np.cross(s[:, 0], s[:, 1])], axis=1)
            else:
                size = s[:, 0, 0] * s[:, 1, 1] - s[:, 0, 1] * s[:, 1, 0]
                cofactors = np.stack([np.stack([s[:, 1, 1], -s[:, 1, 0]], axis=1), np.stack([-s[:, 0, 1], s[:, 0, 0]], axis=1)], axis=1)
            self._slopes = cofactors, (np.sign(size) / (6.0 if self.corners == 4 else 2.0))[:, None]
        return self._slopes

    def none(self, conductivity, terminals=None, skip=None) -> bool:
        """Whether no conductors of this mesh meet without an area, at these conductivities, and none meets one of ``terminals`` so."""
        return not any(self.at(*level) or len(self._bare(level, terminals or {}, skip)[2]) for level in self.levels(conductivity))

    def nodal(self, current_density):
        """(cells, corners) A, or A/m of depth in 2D: what each cell brings to the current balance of each of its corners, sorted
        by node as ``cells`` are. At a node that is not on a terminal all of them add up to 0."""
        cofactors, factor = self._gradients()
        out = np.einsum("tad,td->ta", cofactors, np.asarray(current_density)) * factor
        return np.concatenate([-out.sum(axis=1, keepdims=True), out], axis=1)

    def _carried(self, current_density):
        """(cells,) A m, or A in 2D: the size of the current of each cell times its length."""
        p = np.asarray(self.mesh.nodes, dtype=float)[self.cells]
        s = p[:, 1:] - p[:, :1]
        size = np.abs(np.linalg.det(s)) / (6.0 if self.corners == 4 else 2.0)
        return np.linalg.norm(np.asarray(current_density), axis=1) * size

    def _scales(self, joined, currents, terminals, carried):
        """(N,) A: for the nodes of each body of the cells ``joined``, bodies that share a node being one, the smallest current of a
        terminal that the body reaches, among those that carry one. For a body that reaches none: the largest of all, or, where
        currents go round without a terminal (``carried``), the current of a bar as long as the body that carries as much."""
        cells, name = self.cells[joined], joined.tobytes()
        if name not in self._bodies:
            self._bodies[name] = _joined(self.n, np.repeat(cells[:, :1], self.corners - 1, axis=1), cells[:, 1:])
        body = self._bodies[name]
        held = np.zeros(self.n, dtype=bool)
        held[cells.ravel()] = True
        count, largest = int(body.max()) + 1, max(currents.values(), default=0.0)
        rounds = np.zeros(count)
        if carried is not None:
            x = np.asarray(self.mesh.nodes, dtype=float)[held]
            low, high = np.full((count, x.shape[1]), np.inf), np.full((count, x.shape[1]), -np.inf)
            np.minimum.at(low, body[held], x)
            np.maximum.at(high, body[held], x)
            inside = np.unique(body[held])
            rounds[inside] = np.bincount(body[cells[:, 0]], weights=carried[joined], minlength=count)[inside] / (
                high - low)[inside].max(axis=1)
            largest = max(largest, float(rounds.max()))
        scale = np.full(count, np.inf)
        for key, nodes in terminals.items():
            if currents[key] > IDLE * largest:
                reached = np.unique(body[nodes[held[nodes]]])
                scale[reached] = np.minimum(scale[reached], currents[key])
        lone = np.isinf(scale)
        scale[lone] = largest if carried is None else np.maximum(rounds[lone], IDLE * largest)
        return scale[body]

    def crossings(self, level, brought, terminals, skip, fixed):
        """``(node, crossing, describe, holders)`` of the contacts without an area at one of the ``levels``: the nodes, what goes over at
        each, ``describe(k) -> ((key, width, cell, cell), terminal or None)`` of one of them as ``place`` takes it, and ``holders``
        ``(place in node, cell)``, a cell of every group that meets there. ``brought`` (cells, corners): what each cell brings to the
        balance of its corners (``nodal``), ``fixed`` (N,) the nodes where something else enters it. See ``weight``."""
        n, corners, parted = self.n, self.corners, np.zeros(self.n, dtype=bool)
        places, group, cell, node, name = self._bare(level, terminals, skip)
        if len(cell):
            yield (node, np.abs(_sums(group, brought.ravel()[places], len(cell))),
                   lambda k: ((int(node[k]), corners, int(cell[k]), int(cell[k])), name[k]), (np.arange(len(cell)), cell))
        for keys, width, label, mine, broken, rows in self.at(*level):
            opened = np.unique(keys[mine[broken]])
            if width == corners:
                parted[opened] = True
                opened = opened[~fixed[opened]]
                ends = [(opened, brought[rows].ravel())]
            else:
                one, other = opened // n, opened % n
                free = ~(parted[one] | parted[other])
                opened, one, other = opened[free], one[free], other[free]
                ends = [(opened[~fixed[end]], brought[:, _EDGES[:, k]].ravel()) for k, end in enumerate((one, other))]
            for which, (chosen, gives) in enumerate(ends):
                if not len(chosen):
                    continue
                touched = np.flatnonzero(np.isin(keys, chosen))                       # all holders, good conductors or not
                must = level[0][rows[touched // width]]
                group, of = np.unique(np.stack([keys[touched], label[touched]], axis=1), axis=0, return_inverse=True)
                of = of.ravel()
                good = np.bincount(of, weights=must) > 0                              # groups of those that must be joined
                amount = np.where(good, np.abs(_sums(of, gives[touched], 0)), 0.0)
                place = np.searchsorted(chosen, group[:, 0])
                most = np.zeros(len(chosen))
                np.maximum.at(most, place, amount)
                crossing = np.bincount(place, weights=amount, minlength=len(chosen)) - most
                if width == corners:                                                  # more than two groups: half of in and out
                    crossing = np.minimum(crossing, np.bincount(place, weights=amount, minlength=len(chosen)) / 2)

                def describe(k, chosen=chosen, group=group, good=good, amount=amount, of=of, must=must, touched=touched):
                    sides = np.flatnonzero((group[:, 0] == chosen[k]) & good)
                    sides = sides[np.argsort(-amount[sides], kind="stable")[:2]]
                    return (int(chosen[k]), width,
                            *(int(rows[touched[np.flatnonzero((of == g) & must)[0]] // width]) for g in sides)), None
                held = np.flatnonzero(must)
                held = held[np.unique(of[held], return_index=True)[1]]
                yield (chosen if width == corners else (chosen // n, chosen % n)[which], crossing, describe,
                       (place[of[held]], rows[touched[held] // width]))

    def weight(self, conductivity, current_density, terminals, *, skip=None, rounds=False):
        """``(share, region, region, point, None)`` of the contact that matters most in a solved conduction, or None: the share of a
        terminal's current (``_scales``) that goes over the contacts of one body. Where a conductor meets a terminal, and not another
        conductor, the last is the terminal's name and the regions are both the conductor's. ``current_density`` (cells, dimension) A/m^2, complex
        at one frequency, where a current is the size of its phasor,
        ``terminals`` ``{name: nodes, or faces, of a fixed potential or a given current}``, ``skip`` other nodes where a current
        enters or leaves, ``rounds`` whether currents can go round without a terminal, as those of a temperature difference do.

        At a node that the groups of cells hold apart, what one group brings is the current that went over from the others. At a node
        of a terminal the groups take their current from the terminal: one that has a side on it takes it through that, and what
        another brings went over (``_bare``). Around an edge whose ends are joined some
        other way the balance does not part the groups, and the least that all but one bring to its ends stands for it."""
        levels = self.levels(conductivity)
        if self.none(conductivity, terminals, skip):
            return None
        n, corners = self.n, self.corners
        brought = self.nodal(current_density)
        balance = _sums(self.cells.ravel(), brought.ravel(), n)
        nodes_of = {key: np.unique(faces) for key, faces in terminals.items()}
        currents = {key: float(abs(balance[nodes].sum())) for key, nodes in nodes_of.items()}
        carried = self._carried(current_density) if rounds else None
        if not max(currents.values(), default=0.0) > 0 and not (rounds and carried.any()):
            return None
        fixed = np.zeros(n, dtype=bool)
        for nodes in (*nodes_of.values(), *(() if skip is None else (np.asarray(skip, dtype=int),))):
            fixed[nodes] = True
        found = None
        for level in levels:
            over, worst, end = np.zeros(n), (0.0,), None
            for node, crossing, describe, _holders in self.crossings(level, brought, terminals, skip, fixed):
                np.add.at(over, node, crossing)
                k = int(np.argmax(crossing))
                if crossing[k] > worst[0]:
                    (key, *cells), end = describe(k)
                    worst = float(crossing[k]), key, *cells
            if not worst[0] > 0:
                continue
            scale = self._scales(level[0], currents, nodes_of, carried)
            # the contacts of one terminal's circuit together: bodies with one scale
            share = max(float(over[scale == value].sum()) / value for value in np.unique(scale[over > 0]))
            if found is None or share > found[0]:
                found = (share, *self.place(*worst[1:]), end)
        return found


def find(mesh):
    """``(region, region, point)`` of the first contact without an area, or None. At every node, and around every edge of a
    tetrahedron, the cells that hold it must be joined by sides that hold it too."""
    contacts = Contacts(mesh)
    for keys, width, _label, mine, broken, rows in contacts.at():
        one, other = mine[broken[0]], mine[broken[0] + 1]
        return contacts.place(keys[one], width, rows[one // width], rows[other // width])
    return None


def _levels(mesh, conductivity):
    """For each region's conductivity (its geometric mean, where it follows a temperature), the cells of the regions that
    conduct at least as well, and those of the regions within ``RATIO`` of it, which may join them."""
    regions, logs = np.asarray(mesh.regions), np.log(np.asarray(conductivity, dtype=float))
    count = np.bincount(regions, minlength=len(mesh.region_names))
    mean = np.exp(np.bincount(regions, weights=logs, minlength=len(count)) / np.maximum(count, 1))
    seen, out = set(), []
    for level in sorted(set(mean[count > 0].tolist()), reverse=True):
        # two values that rounding alone parts are one
        joined, joining = ((mean >= limit * (1 - 1e-9)) & (count > 0) for limit in (level, level / RATIO))
        if (key := (joined.tobytes(), joining.tobytes())) not in seen:
            seen.add(key)
            out.append((joined[regions], joining[regions]))
    return out


def flag(doc, mesh, conductivity, current_density, terminals, **more) -> Contacts:
    """Add ``W-CONTACT-WITHOUT-AREA`` to ``doc``, a solved conduction on ``mesh`` with ``conductivity`` (cells,) S/m and
    ``current_density`` (cells, dimension) A/m^2 between ``terminals``, once, where more than ``SHARE`` of a terminal's current goes
    over such contacts. ``more`` goes to ``Contacts.weight``. Returns the contacts, whose sides another check of the same mesh can use."""
    contacts = Contacts(mesh)
    _tell(doc, contacts.weight(conductivity, current_density, terminals, **more), bounded=not more.get("rounds"))
    return contacts


def flag_history(doc, mesh, steps, terminals, **more) -> None:
    """``flag`` of a solve through times, once: ``steps`` yields ``(start, end, conductivity, current_density)`` of every interval,
    the last two as functions. Every interval with a current is looked at and the largest share is told: no time stands for the
    others, as a conductivity may change with the temperature and a voltage is off at some of them. Where the shares differ by more
    than a tenth the interval is named."""
    contacts, found, least, last = Contacts(mesh), None, np.inf, (None, None)
    for start, end, conductivity, current_density in steps:
        sigma = conductivity()
        if contacts.none(sigma, terminals, more.get("skip")):
            continue
        j = current_density()
        if last[0] is not None and np.array_equal(sigma, last[0]) and np.array_equal(j, last[1]):
            continue
        last = sigma, j
        share = contacts.weight(sigma, j, terminals, **more)
        if share is not None:
            least = min(least, share[0])
            if found is None or share[0] > found[0][0]:
                found = share, (start, end)
    if found is not None:
        _tell(doc, found[0], "" if least > 0.9 * found[0][0] else f". Of the study's times it is worst from {found[1][0]:.4g} to {found[1][1]:.4g} s")


def _tell(doc, found, when="", bounded=False) -> None:
    """Add the warning for ``found`` of ``Contacts.weight``. ``bounded``: of a steady conduction between terminals, where in 3D a small
    share bounds the error of the currents (``SMALL_SHARE``; not measured in 2D)."""
    if found is None or not found[0] > SHARE:
        return
    from physmat.units import Diagnostic

    from .diagnostics import report_late
    share_of_current, one, other, at, end = found
    how = "along an edge or at a point" if len(at) == 3 else "at a point"
    share = "overlap or share a face" if len(at) == 3 else "overlap or share a side"
    who = f"two parts of the conductor {one}" if one == other else f"the conductors {one} and {other}"
    what = f"Draw them so that they {share} there, or leave a gap or an insulator between them"
    if end is not None:
        who = f"the conductor {one} and the boundary {end}"
        what = f"Let the boundary take a {'face' if len(at) == 3 else 'side'} of the conductor there, or end before it"
    use = "do not use the currents and the power of this answer"
    if bounded and len(at) == 3 and share_of_current <= SMALL_SHARE:
        use = (f"about {100 * share_of_current:.2g} % of a terminal's current goes over it. The currents between the terminals and the power are off "
               "by no more than about that share, but do not use the current density and the heat near the contact, or in a part that only the "
               "contact feeds")
    (name, entry), = doc.si["physics"].items()
    path = f"physics.{name}" + (".prescribed_electric_potential" if entry.get("prescribed_electric_potential") else "")
    report_late(doc, Diagnostic(CODE, path, (
        f"{who} meet only {how} near ({', '.join(f'{float(v):.4g}' for v in at)}) m. Such a contact has no "
        f"area for a current to pass, and what the elements let through there depends on the mesh: {use}. {what}{when}")))
