# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CONTACT-WITHOUT-AREA`` of the 3D heat solves: bodies that meet along an edge or at a point only, and heat that the elements
carry across.

The contacts, and the rule of what joins two bodies, are those of a current (``contact_without_area``). Two things differ.

- Heat enters and leaves everywhere: from a source, through a face, into the heat that a body stores. What the cells of one body
  take so at a node is taken out of its balance first; what is left went over from the other.
- There is no circuit to measure it by. The same problem is solved once more on the same mesh with the contact open: every node
  doubled for each group of cells that faces join there, so that no heat passes. A contact counts when a body's mean temperature, or
  the highest or the lowest temperature, moves by more than ``MOVED`` of the span. A problem that then has no answer, a body that
  nothing else cools or holds, is told as that. Where a poor conductor fills the space beside the contact no node can be doubled:
  there the share of the heat that a part exchanges with the outside and that goes over the contact is the measure.

The second solve is made only where there is such a contact. ``Watch.steady`` and ``Watch.history`` read the answer of a solve and
write no number of it."""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np

from .contact_without_area import _FACES, _SIDES, CODE, RATIO, Contacts, _joined, _sums

__all__ = ["CODE", "Watch"]

#: a contact is told when opening it moves a temperature by more than this part of the span of the temperatures
MOVED = 0.02
#: and where it cannot be opened, when more than this share of the heat that one of the parts exchanges goes over it
SHARE = 0.01
#: a fluid joins two solids in it that conduct up to this many times more
FLUID = 5.0
#: a part that exchanges less than this share of the most that one does exchanges nothing
IDLE = 1e-9

_OUTWARD = ("outward_prescribed_heat_rate", "outward_convective_heat_rate", "outward_radiative_heat_rate",
            "outward_natural_convective_heat_rate", "outward_enclosure_radiative_heat_rate")


def _scalar(conductivity):
    """(T,) W/(m K) of conductivities (T,), or (T, d, d): of a tensor the geometric mean of its principal ones."""
    k = np.asarray(conductivity, dtype=float)
    return k if k.ndim == 1 else np.cbrt(np.linalg.det(k)) if k.shape[-1] == 3 else np.sqrt(np.linalg.det(k))


def _even(temperature) -> bool:
    """Whether a solve has one temperature all through, so that no heat goes anywhere."""
    return not np.ptp(temperature) > 1e-9 * np.max(np.abs(temperature))


def _any(mesh, held, conductivity) -> bool:
    """Whether ``mesh`` may have a contact without an area, for a part of the memory that ``Contacts`` of all of it takes: a node with
    one only lies on the outside or between two regions, and the cells that hold such nodes are all that is looked at."""
    tets, regions = np.asarray(mesh.tets), np.asarray(mesh.regions)
    there, first = np.zeros(mesh.num_nodes, dtype=bool), np.full(mesh.num_nodes, -1, dtype=np.int32)
    for faces in mesh.tagged_faces.values():
        there[np.asarray(faces, dtype=np.int64).ravel()] = True
    for corner in tets.T:
        first[corner] = regions
    for corner in tets.T:                                  # a node of two regions differs from the last one written there
        there[corner[first[corner] != regions]] = True
    rows = np.flatnonzero(there[tets].any(axis=1))
    part = SimpleNamespace(tets=tets[rows], regions=regions[rows], region_names=mesh.region_names, num_nodes=mesh.num_nodes)
    contacts = Contacts(part)
    if held:
        contacts.terminal_sides = _sides(contacts, held)
    for level in contacts.levels(conductivity[rows]):
        if len(contacts._bare(level, held)[2]):
            return True
        for keys, width, _label, mine, broken, _rows in contacts.at(*level):
            key = keys[mine[broken]]                       # elsewhere the cells left out part what belongs together
            if np.any(there[key] if width == 4 else there[key // contacts.n] & there[key % contacts.n]):
                return True
    return False


def _sides(contacts, held):
    """The sides of the fixed temperatures ``held`` ``{name: (F, 3) faces}`` for ``Contacts.terminal_sides``; None above the 2e6 nodes
    at which a side's number no longer fits."""
    return np.concatenate([contacts.side_keys(v) for v in held.values()]) if contacts.n < 2_000_000 else None


class Watch:
    """The contacts without an area of a heat solve of galerkin on ``mesh`` (four-node tetrahedra): ``arguments`` are the solver's, ``held``
    ``{name: (F, 3) faces}`` its fixed temperatures and ``conductivity`` (T,) or (T, 3, 3) that of its cells. ``bool`` of it is False when
    the mesh has none: then nothing else is computed."""

    def __init__(self, mesh, held, conductivity, arguments):
        held, conductivity = {k: np.asarray(v, dtype=np.int64) for k, v in held.items() if len(v)}, _scalar(conductivity)
        self.mesh, self.arguments, self.found = mesh, arguments, _any(mesh, held, conductivity)
        if not self.found:
            return
        self.contacts = c = Contacts(mesh)
        self.held = {k: np.unique(v) for k, v in held.items()}
        if held:
            c.terminal_sides = _sides(c, held)
        self.volumes = np.abs(np.asarray(mesh.volumes(), dtype=float))
        self.fixed = np.zeros(c.n, dtype=bool)
        for nodes in self.held.values():
            self.fixed[nodes] = True
        #: of every tag through which heat passes: its flux, W/m^2, or None and its (h, ambient) or None
        faces = {tag: (float(q), None) for tag, q in (arguments.get("inward_heat_flux") or {}).items()}
        for tag, pair in (arguments.get("convection") or {}).items():
            faces[tag] = faces.get(tag, (None, None))[0], pair
        for key in ("radiation", "natural_convection", "enclosure_radiation"):
            faces.update({tag: (None, None) for tag in arguments.get(key) or {} if tag not in faces})
        self.faces = faces
        # the cell and the corners in it of every such face
        nodes_of = {tag: np.sort(np.asarray(mesh.tagged_faces[tag], dtype=np.int64).reshape(-1, 3), axis=1) for tag in faces}
        near = np.zeros(c.n, dtype=bool)
        for nodes in nodes_of.values():
            near[nodes] = True
        rows = np.flatnonzero(near[c.cells].sum(axis=1) >= 3)
        sides = {tuple(face): t for t, cell in zip(rows.tolist(), c.cells[rows][:, _FACES].tolist()) for face in cell}
        self.surface = []                                # of each tag: its faces, their cells, their corners in them, their areas
        for tag, nodes in nodes_of.items():
            cells = np.array([sides[tuple(face)] for face in nodes.tolist()], dtype=int)
            p = np.asarray(mesh.nodes, dtype=float)[nodes]
            area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
            self.surface.append((tag, nodes, cells, np.argmax(c.cells[cells][:, None, :] == nodes[:, :, None], axis=2), area))

    def __bool__(self):
        return self.found

    # -- what each cell takes from the outside -------------------------------------------------------

    def _through_faces(self, temperature, rate):
        """(T, 4) W that each cell takes at its corners through its faces with a condition. ``rate`` (N,) W is what the solve took
        there in all: what a flux and a convection do not account for (radiation) is split by the area of the other faces."""
        out, others = np.zeros(self.contacts.cells.shape), np.zeros(self.contacts.cells.shape)
        for tag, nodes, cells, corners, area in self.surface:
            flux, convection = self.faces[tag]
            if flux is not None:
                np.add.at(out, (cells[:, None], corners), (flux * area / 3.0)[:, None])
            if convection is not None:
                h, ambient = convection
                T = temperature[nodes] - ambient
                np.add.at(out, (cells[:, None], corners), -h * area[:, None] / 12.0 * (T.sum(axis=1, keepdims=True) + T))
            if flux is None and convection is None:
                np.add.at(others, (cells[:, None], corners), (area / 3.0)[:, None])
        at = self.contacts.cells.ravel()
        left, weight = rate - _sums(at, out.ravel(), self.contacts.n), _sums(at, others.ravel(), self.contacts.n)
        return out + others * np.divide(left, weight, out=np.zeros_like(left), where=weight > 0)[self.contacts.cells]

    def _stored(self, capacity, change):
        """(T, 4) W that each cell keeps at its corners: ``capacity`` (T,) J/(m^3 K), ``change`` (N,) K/s."""
        rate = change[self.contacts.cells]
        return (capacity * self.volumes / 20.0)[:, None] * (rate.sum(axis=1, keepdims=True) + rate)

    def _generated(self, source):
        """(T, 4) W of ``source`` (T,) W/m^3."""
        return np.repeat((np.asarray(source, dtype=float) * self.volumes / 4.0)[:, None], 4, axis=1)

    # -- the judgement -------------------------------------------------------------------------------

    def judge(self, conductivity, flux, taken, reaction, shut=None):
        """``(share, region, region, point, name or None, body or None)`` of the contact that matters most, or None. ``flux`` (T, 3) W/m^2,
        ``taken`` (T, 4) W what each cell takes from the outside at its corners, ``reaction`` (N,) W what a fixed temperature gives,
        ``shut`` (N,) the nodes that are not looked at. ``name`` is that of a fixed temperature where a body meets that, ``body``
        the region of a body that exchanges nothing."""
        c = self.contacts
        brought = c.nodal(flux) + taken
        whole = np.ones(len(c.cells), dtype=bool)
        found = None
        for level in [*c.levels(_scalar(conductivity)), None]:         # None: every cell joins, which shows a body that nothing else reaches
            lone = level is None
            joined, joining = level = (whole, whole) if lone else level
            both = joining[c.first // c.corners] & joining[c.second // c.corners]
            part = _joined(len(c.cells), c.first[both] // c.corners, c.second[both] // c.corners)
            count = int(part.max()) + 1
            over, worst, meeting = np.zeros(count), {}, np.zeros(c.n, dtype=bool)
            for node, crossing, describe, (place, cell) in c.crossings(level, brought, self.held, None, self.fixed):
                meeting[node] = True
                if shut is not None:
                    crossing = np.where(shut[node], 0.0, crossing)
                    if not crossing.any():
                        continue
                pairs = np.unique(np.stack([place, part[cell]], axis=1), axis=0)
                np.add.at(over, pairs[:, 1], crossing[pairs[:, 0]])
                for p in np.unique(pairs[:, 1]).tolist():
                    of = pairs[pairs[:, 1] == p, 0]
                    k = int(of[np.argmax(crossing[of])])
                    if p not in worst or crossing[k] > worst[p][0]:
                        worst[p] = (float(crossing[k]), *describe(k))
            if not worst:
                continue
            given = np.where(meeting, 0.0, reaction)     # at a contact on a fixed face nothing tells whose it is
            of_node = np.full(c.n, -1)
            of_node[c.cells[joined].ravel()] = np.repeat(part[joined], c.corners)
            own = of_node >= 0
            cell_part = np.repeat(part[joined], c.corners)
            came, went = (np.bincount(of_node[own], weights=np.maximum(sign * given[own], 0.0), minlength=count)
                          + np.bincount(cell_part, weights=np.maximum(sign * taken[joined].ravel(), 0.0), minlength=count)
                          for sign in (1, -1))
            exchanged = np.maximum(came, went)
            most = float(exchanged.max())
            if not lone and not (exchanged[list(worst)] > IDLE * most).all():
                # a part without a source or a sink of its own: what goes in and out of it through the poor conductor around it
                count_n = count * c.n
                through = _sums((part[:, None] * c.n + c.cells).ravel(), brought.ravel(), count_n)[joined_of := np.unique(
                    (part[joined][:, None] * c.n + c.cells[joined]).ravel())]
                of, at = joined_of // c.n, joined_of % c.n
                through[meeting[at]] = 0.0
                passed = np.maximum(*(np.bincount(of, weights=np.maximum(sign * through, 0.0), minlength=count) for sign in (1, -1)))
                exchanged = np.where(exchanged > IDLE * most, exchanged, passed)
                most = max(most, float(exchanged.max()))
            for p, (_amount, (key, width, *cells), name) in worst.items():
                idle = not exchanged[p] > IDLE * most
                if lone != idle:
                    continue                              # an idle part may take its temperature from a poor conductor around it
                share = np.inf if idle else float(over[p] / exchanged[p])
                if found is None or share > found[0]:
                    body = self.mesh.region_names[int(np.asarray(self.mesh.regions)[np.flatnonzero(part == p)[0]])] if idle else None
                    found = share, *c.place(key, width, *(cells * 2)[:2]), name, body
        return found

    # -- the contact open ----------------------------------------------------------------------------

    def opened(self):
        """``(mesh, old, held, tets, shut)``: the mesh with the contacts open, the old node of each of its nodes, its nodes of fixed
        temperature (a body that meets one only without a face is left free), its cells, and (N,) the old nodes that were doubled
        or let go; None where there are none."""
        from galerkin import Mesh3D
        c, mesh = self.contacts, self.mesh
        label = _joined(c.cells.size, *((f // 4 * 4)[:, None] + _FACES[f % 4] for f in (c.first, c.second)))
        _, first, new = np.unique(label, return_index=True, return_inverse=True)
        new, old = new.reshape(c.cells.shape), c.cells.ravel()[first]
        whole = np.ones(len(c.cells), dtype=bool)
        loose = np.unique(new.ravel()[c._bare((whole, whole), self.held)[0]])
        shut = np.bincount(old, minlength=c.n) > 1
        shut[old[loose]] = True
        if not shut.any():
            return None
        held = self.fixed[old].copy()
        held[loose] = False
        tets = np.empty_like(new)
        np.put_along_axis(tets, np.argsort(np.asarray(mesh.tets, dtype=np.int64), axis=1), new, axis=1)
        # every tagged face, its corners in their order, on the new nodes of the cell that has it
        outer = np.setdiff1d(np.arange(c.cells.size), np.concatenate([c.first, c.second]))
        outer = np.concatenate([outer, c.first])
        faces = c.cells[outer // 4][np.arange(len(outer))[:, None], _FACES[outer % 4]]
        sides, tags = {tuple(face): t for face, t in zip(faces.tolist(), (outer // 4).tolist())}, {}
        for tag, nodes in mesh.tagged_faces.items():
            nodes = np.asarray(nodes, dtype=np.int64).reshape(-1, 3)
            cells = np.array([sides[tuple(sorted(face))] for face in nodes.tolist()], dtype=int)
            tags[tag] = new[cells[:, None], np.argmax(c.cells[cells][:, None, :] == nodes[:, :, None], axis=2)]
        return (Mesh3D(nodes=np.asarray(mesh.nodes, dtype=float)[old], tets=tets, regions=np.asarray(mesh.regions),
                       region_names=list(mesh.region_names), tagged_faces=tags), old, np.flatnonzero(held), tets, shut)

    def _tell(self, doc, judge, answer, solve, arguments):
        """Judge ``answer`` (S, N) K and tell the contact found by what ``solve(mesh, **arguments)`` gives with it open."""
        from .diagnostics import SOLVE_FAILED, not_checked
        found = judge()
        if found is None:
            return False
        opened = self.opened()
        if opened is None:
            return tell(doc, found)
        mesh, old, held, tets, shut = opened
        fixed = arguments["prescribed_temperature"]
        given = {**arguments, "prescribed_temperature": {int(n): fixed[int(old[n])] for n in held.tolist()}}
        if "initial_temperature" in given:
            given["initial_temperature"] = np.asarray(given["initial_temperature"], dtype=float)[old]
        part = _joined(len(tets), self.contacts.first // 4, self.contacts.second // 4)
        if "initial_temperature" not in given:             # a steady problem needs something that holds each body's temperature
            kept = np.zeros(int(part.max()) + 1, dtype=bool)
            kept[part[np.isin(tets, held).any(axis=1)]] = True
            for tag, _nodes, cells, _corners, _area in self.surface:
                if any(tag in (arguments.get(key) or {}) for key in ("convection", "radiation", "natural_convection", "enclosure_radiation")):
                    kept[part[cells]] = True
            if not kept.all():
                return tell(doc, (np.inf, *found[1:]))
        try:
            other = np.atleast_2d(np.asarray(solve(mesh, **given).temperature, dtype=float))
            if not np.isfinite(other).all():
                raise ArithmeticError("not finite")
        except SOLVE_FAILED as exc:                        # the share of the heat is left to tell it by
            if not tell(doc, found):
                not_checked(doc, f"physics.{doc.sole_physics()[0]}", "How much a contact without an area changes", exc,
                            "draw the bodies so that they share a face there, or leave a gap")
            return True
        weight = np.bincount(part, weights=self.volumes)
        mean, mean_open = (np.stack([np.bincount(part, weights=T[cells].mean(axis=1) * self.volumes) / weight for T in rows])
                           for rows, cells in ((answer, np.asarray(self.mesh.tets)), (other, tets)))
        apart = np.abs(mean - mean_open)
        limit = MOVED * max(float(np.ptp(answer)), float(np.ptp(other)))
        if max(float(apart.max()), abs(float(answer.max() - other.max())), abs(float(answer.min() - other.min()))) > limit:
            k, p = np.unravel_index(int(np.argmax(apart)), apart.shape)
            region = self.mesh.region_names[int(np.asarray(self.mesh.regions)[np.flatnonzero(part == p)[0]])]
            return tell(doc, found, (region, float(mean[k, p]), float(mean_open[k, p]), float(answer.max()), float(other.max())))
        return tell(doc, judge(shut))                      # what could not be opened is left

    def steady(self, doc, solution, how=None):
        """Judge a steady ``solution`` and add the warning to ``doc``; whether it was told. ``how``: further arguments of its solve."""
        from galerkin.thermal3d import solve_steady_heat_3d
        if not self.found or _even(solution.temperature):
            return False
        temperature = np.asarray(solution.temperature, dtype=float)
        taken = self._through_faces(temperature, self._rate(solution)) + self._generated(
            np.broadcast_to(np.asarray(solution.heat_source_density, dtype=float), (len(self.volumes),)))

        def judge(shut=None):
            return self.judge(solution.thermal_conductivity, solution.heat_flux, taken,
                              np.asarray(solution.reaction_heat_rate, dtype=float), shut)
        return self._tell(doc, judge, temperature[None], solve_steady_heat_3d, {**self.arguments, **(how or {})})

    def _rate(self, solution, k=...):
        """(N,) W that came in through the faces, in the interval ``k`` of a transient solve."""
        return -sum((np.asarray(r, dtype=float)[k] for r in (getattr(solution, key, None) for key in _OUTWARD) if r is not None),
                    np.zeros(self.contacts.n))

    def history(self, doc, solution, conductivity, capacity, source):
        """``steady`` of a transient solve, judged in the interval in which the largest share goes over. ``conductivity(temperature of the
        cells)`` (T,) or (T, 3, 3), ``capacity`` (T,) J/(m^3 K), ``source(interval)`` (T,) W/m^3."""
        from galerkin.transient_heat3d import solve_transient_heat_3d
        if not self.found or _even(solution.temperature):
            return False
        times, T = np.asarray(solution.time, dtype=float), np.asarray(solution.temperature, dtype=float)
        cofactors, factor = self.contacts._gradients()

        def judge(shut=None):
            found = None
            for k in range(len(times) - 1):
                corner = T[k + 1][self.contacts.cells]
                slope = np.einsum("tad,ta->td", cofactors, corner[:, 1:] - corner[:, :1]) * factor / self.volumes[:, None]
                conducts = np.asarray(conductivity(corner.mean(axis=1)), dtype=float)
                flux = -(conducts[:, None] * slope if conducts.ndim == 1 else np.einsum("tij,tj->ti", conducts, slope))
                taken = (self._through_faces(T[k + 1], self._rate(solution, k)) + self._generated(source(k))
                         - self._stored(capacity, (T[k + 1] - T[k]) / (times[k + 1] - times[k])))
                share = self.judge(conducts, flux, taken, np.asarray(solution.reaction_heat_rate[k], dtype=float), shut)
                if share is not None and (found is None or share[0] > found[0]):
                    found = share
            return found
        middles = 0.5 * (times[1:] + times[:-1])
        return self._tell(doc, judge, T, solve_transient_heat_3d, {
            **self.arguments, "heat_source_density": lambda middle: source(int(np.argmin(np.abs(middles - middle))))})


# -- where no contact can be opened: plane meshes, whose space a poor conductor always fills, and solids in a fluid ------

class Beside(Watch):
    """The contacts of a heat solve beside something that conducts more than 20 times less, which are judged by the share of the heat
    that goes over them: on triangles, whose regions fill the plane, and between the solids of a fluid. ``conductivity``, ``held`` and
    ``bool`` are those of ``Watch``, ``held`` with edges (E, 2) in a plane mesh; ``swept`` (T,) m is the way around the axis."""

    def __init__(self, mesh, held, conductivity, swept=None):
        self.mesh, conductivity = mesh, _scalar(conductivity)
        solid = hasattr(mesh, "tets")
        held = {k: np.asarray(v, dtype=np.int64).reshape(-1, 3 if solid else 2) for k, v in held.items() if len(v)}
        self.held = {k: np.unique(v) for k, v in held.items()}
        if solid and not _any(mesh, held, conductivity):
            self.found = False
            return
        self.contacts = c = Contacts(mesh)
        if held:
            c.terminal_sides = _sides(c, held)
        self.found = solid or not c.none(conductivity, self.held)
        if not self.found:
            return
        self.swept = np.ones(len(c.cells)) if swept is None else np.asarray(swept, dtype=float)
        size = np.abs(np.linalg.norm(c._gradients()[1], axis=1))              # 1/6 or 1/2, for the shape only
        p = np.asarray(mesh.nodes, dtype=float)[c.cells]
        self.volumes = np.abs(np.linalg.det(p[:, 1:] - p[:, :1])) * size * self.swept
        self.fixed = np.zeros(c.n, dtype=bool)
        for nodes in self.held.values():
            self.fixed[nodes] = True
        # the outside of each cell at each of its corners: what comes in through a face is split by it
        alone = np.ones(c.cells.size, dtype=bool)
        alone[c.first] = alone[c.second] = False
        sides = np.flatnonzero(alone)
        on_side = _FACES if solid else _SIDES
        at = p[sides // c.corners][np.arange(len(sides))[:, None], on_side[sides % c.corners]]
        area = (0.5 * np.linalg.norm(np.cross(at[:, 1] - at[:, 0], at[:, 2] - at[:, 0]), axis=1) if solid
                else np.linalg.norm(at[:, 1] - at[:, 0], axis=1))
        self.outside = np.zeros(c.cells.shape)
        np.add.at(self.outside, ((sides // c.corners)[:, None], on_side[sides % c.corners]), area[:, None])

    def _split(self, rate, weight):
        """(T, corners) W: the nodal ``rate`` (N,) split by ``weight`` (T, corners) of the cells that hold the node."""
        at = self.contacts.cells
        whole = _sums(at.ravel(), weight.ravel(), self.contacts.n)
        return weight * np.divide(rate, whole, out=np.zeros(self.contacts.n), where=whole > 0)[at]

    def at(self, conductivity, flux, *, generated, source, outward, reaction, stored=None, capacity=None):
        """``judge`` of one state: the cells' ``conductivity`` and ``flux``, the nodal rates (N,) of the solve, ``generated`` with the
        ``source`` (T,) W/m^3 that made it, ``outward`` through the outside, the ``reaction`` of the fixed temperatures, and ``stored`` with
        the ``capacity`` (T,) J/(m^3 K)."""
        flat = np.ones((1, self.contacts.corners))
        taken = (self._split(generated, (np.abs(source) * self.volumes)[:, None] * flat) - self._split(outward, self.outside))
        if stored is not None:
            taken -= self._split(stored, (capacity * self.volumes)[:, None] * flat)
        return self.judge(conductivity, np.asarray(flux, dtype=float) * self.swept[:, None], taken, reaction)


def _rate(solution, name, k=None):
    """(N,) the nodal rate ``name`` of a plane solution, W or W/m, in the step ``k`` of a history, or None."""
    fields = type(solution).__dataclass_fields__
    value = next((getattr(solution, key) for key in (name, f"{name}_per_depth") if key in fields), None)
    return None if value is None else np.asarray(value, dtype=float) if k is None else np.asarray(value, dtype=float)[k]


def _each(mesh, value):
    """(M,) the value of each cell: of one number, of a region's, of a cell's, or of an ``ElementHeatSource``."""
    value = getattr(value, "values", value) if not isinstance(value, dict) else value
    if value is None:
        return np.zeros(len(mesh.regions))
    if isinstance(value, dict):
        value = np.array([float(value.get(r, 0.0)) for r in mesh.region_names])[np.asarray(mesh.regions)]
    return np.broadcast_to(np.asarray(value, dtype=float), (len(mesh.regions),))


def _conducts(mesh, given, temperature):
    """(M,) or (M, 2, 2) W/(m K) of each triangle for galerkin's ``thermal_conductivity``, a law of the temperature at its mean there."""
    mean = np.asarray(temperature, dtype=float)[np.asarray(mesh.triangles)].mean(axis=1)
    regions = np.asarray(mesh.regions)
    table = given if isinstance(given, dict) else dict.fromkeys(mesh.region_names, given)
    values = [np.asarray(table[r].evaluate(mean) if hasattr(table[r], "evaluate") else table[r], dtype=float) for r in mesh.region_names]
    if not any(v.ndim == 2 for v in values):
        return np.choose(regions, [np.broadcast_to(v, mean.shape) for v in values]) if len(values) < 32 else np.array(
            [np.broadcast_to(values[r], mean.shape)[i] for i, r in enumerate(regions.tolist())])
    full = [v if v.ndim == 2 else np.multiply.outer(np.broadcast_to(v, mean.shape), np.eye(2)) for v in values]
    return np.stack([np.broadcast_to(v, (len(mean), 2, 2)) for v in full])[regions, np.arange(len(mean))]


_FLAT = ("outward_prescribed_heat_rate", "outward_convective_heat_rate", "outward_radiative_heat_rate",
         "outward_natural_convective_heat_rate", "outward_enclosure_radiative_heat_rate")


def flat(doc, mesh, arguments, solution, *, source=None, capacity=None) -> bool:
    """Judge a solve of galerkin's plane or axisymmetric heat on triangles and add the warning to ``doc``; whether it was told.
    ``arguments``: those of its solve; ``source`` the heat where the arguments do not hold it; ``capacity`` J/(m^3 K) of a history,
    every step of which is looked at. Nothing is asked where a contact of a current is told already: it is the same drawing."""
    if (any(d.code == CODE for d in doc.diagnostics) or len(mesh.region_names or ()) < 2 or int(arguments.get("element_order", 1)) != 1
            or _even(solution.temperature)):
        return False
    (entry,) = doc.si["physics"].values()
    held = {tag: mesh.boundary_edges[tag] for tag in entry.get("prescribed_temperature") or {} if tag in mesh.boundary_edges}
    T = np.atleast_2d(np.asarray(solution.temperature, dtype=float))
    given = arguments["thermal_conductivity"]
    swept = None
    if getattr(solution, "coordinate_system", "cartesian") == "axisymmetric":
        swept = 2.0 * np.pi * np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.triangles), 0].mean(axis=1)
    beside = Beside(mesh, held, _conducts(mesh, given, T[-1]), swept)
    if not beside:
        return False
    nothing, found = np.zeros(mesh.num_nodes), None
    source = arguments.get("heat_source_density") if source is None else source
    times = np.asarray(arguments["time"], dtype=float) if capacity is not None else None
    cofactors, factor = beside.contacts._gradients()
    size = beside.volumes / beside.swept
    for k in range(1 if times is None else len(times) - 1):
        now = T[0 if times is None else k + 1]
        at = None if times is None else k
        corner = now[beside.contacts.cells]
        slope = np.einsum("tad,ta->td", cofactors, corner[:, 1:] - corner[:, :1]) * factor / size[:, None]
        conducts = _conducts(mesh, given, now)
        flux = -(conducts[:, None] * slope if conducts.ndim == 1 else np.einsum("tij,tj->ti", conducts, slope))
        rates = [r for r in (_rate(solution, name, at) for name in _FLAT) if r is not None]
        generated = _rate(solution, "generated_heat_rate", None if at is None else k + 1)
        heat = source(0.5 * (times[k] + times[k + 1])) if callable(source) else source
        share = beside.at(conducts, flux, generated=generated, source=_each(mesh, heat), outward=sum(rates, nothing),
                          reaction=_rate(solution, "reaction_heat_rate", at),
                          **({} if at is None else {"stored": _rate(solution, "heat_storage_rate", k), "capacity": _each(mesh, capacity)}))
        if share is not None and (found is None or share[0] > found[0]):
            found = share
    return tell(doc, found)


def among_solids(doc, mesh, arguments, solution, fluids) -> bool:
    """Judge the solids of a conjugate heat ``solution`` of galerkin in 3D, which meet beside the fluid, and add the warning to
    ``doc``; whether it was told. ``fluids``: the regions of the fluid, which joins solids that conduct up to ``FLUID`` times more.
    What it carries is no part of the share: only what the solids bring to a contact is read. A wall that ends at the rim of an inlet
    of given temperature, as every tube does, is no contact: only a fixed temperature on a solid is one that a solid can meet."""
    if _even(solution.temperature):
        return False
    held = {tag: mesh.tagged_faces[tag] for tag in arguments["prescribed_temperature"] if tag in mesh.tagged_faces}
    conducts = _each(mesh, arguments["thermal_conductivity"])
    wet = np.isin(np.asarray(mesh.regions), [mesh.region_names.index(name) for name in fluids])
    conducts = np.where(wet, conducts * FLUID / RATIO, conducts)           # read only to find what joins two solids
    there = np.zeros(mesh.num_nodes, dtype=bool)
    for faces in held.values():
        there[np.asarray(faces)] = True
    tets = np.asarray(mesh.tets)[~wet]
    solid = {tuple(face) for face in np.sort(tets[there[tets].sum(axis=1) > 2][:, _FACES], axis=2).reshape(-1, 3).tolist()}
    on_solid = {tag: np.array([face for face in np.asarray(faces).tolist() if tuple(sorted(face)) in solid], dtype=np.int64)
                for tag, faces in held.items()}
    beside = Beside(mesh, on_solid, conducts)
    if not beside:
        return False
    beside.fixed |= there

    def nodal(name):
        """(N,) W at the vertices: half of what the middle of an edge has belongs to each of its ends."""
        rate = getattr(solution, name)
        if rate is None:
            return np.zeros(mesh.num_nodes)
        out = np.array(rate, dtype=float)[:mesh.num_nodes]
        if solution.edges is not None:
            np.add.at(out, np.asarray(solution.edges), 0.5 * np.asarray(rate, dtype=float)[mesh.num_nodes:, None])
        return out
    return tell(doc, beside.at(conducts, solution.heat_flux, generated=nodal("generated_heat_rate"),
                               source=_each(mesh, arguments["heat_source_density"]), reaction=nodal("reaction_heat_rate"),
                               outward=nodal("outward_prescribed_heat_rate") + nodal("outward_convective_heat_rate")))


def tell(doc, found, moved=None) -> bool:
    """Add the warning for ``found`` of ``Watch.judge`` to ``doc``; whether it was. ``moved``: ``(region, K, K, K, K)``, a body, its mean
    temperature in the answer and with the contact open, and the highest temperature in both. Without it the share has to be above
    ``SHARE``; it is infinite where a body has no other heat or the problem no answer with the contact open."""
    if found is None or moved is None and not found[0] > SHARE:
        return False
    from physmat.units import Diagnostic

    from .diagnostics import report_late
    share, one, other, at, name, body = found
    (entry, _p), = doc.si["physics"].items()
    who = f"two parts of {one}" if one == other else f"{one} and {other}"
    how, side = ("only along an edge or at a point", "face") if len(at) == 3 else ("at a point only", "side")
    what = f"Draw them so that they overlap or share a {side} there, or leave a gap between them"
    if name is not None:
        who = f"{one} and the fixed temperature {name}"
        what = f"Let the fixed temperature take a {side} of it there, or end before it"
    if moved is not None:
        region, mean, opened, highest, highest_open = moved
        why = (f"with the contact open, on the same mesh, {region} would be at {opened:.5g} K on the mean and not {mean:.5g} K, and the "
               f"highest temperature {highest_open:.5g} K and not {highest:.5g} K")
    elif body is not None:
        why = f"{body} exchanges no heat otherwise, so its temperature is only that of the contact"
    elif np.isinf(share):
        why = "with the contact open a part has nothing that holds its temperature, and the problem has no answer"
    else:
        why = f"{'about all' if share > 0.95 else f'about {100 * share:.2g} %'} of the heat that one of them exchanges goes over it"
    report_late(doc, Diagnostic(CODE, f"physics.{entry}", (
        f"{who} meet {how} near ({', '.join(f'{float(v):.4g}' for v in at)}) m. Such a contact has no area "
        f"for heat to pass, but the elements let it through, by an amount that depends on the mesh: {why}. Do not use the temperatures "
        f"of this answer. {what}")))
    return True
