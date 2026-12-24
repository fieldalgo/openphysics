# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Equilibrium states of a corotational shell and the steps along their path, for galerkin.shell_path and
galerkin.shell_damage_path. Internal module, consistent units; docs/packages/galerkin/shell_path.md describes the rules."""
from __future__ import annotations

from collections.abc import Mapping, Sequence

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from . import _shell_corotational as _co
from . import shell as _sh
from ._public import refuse_text
from .core.checks import contains_live
from .core.eigen import arpack_rng

#: a Newton correction below this fraction of the step ends the iteration, and at most this many iterations; more only while
#: each correction is below SHRINKING times the last: beside a symmetric bifurcation the equation is like x^3 = 0, whose
#: iteration gains a third each time
CORRECTION, ITERATIONS, MOST_ITERATIONS, SHRINKING = 1e-8, 14, 45, 0.75
#: unbalanced force at the level of rounding: this many units of rounding of each facet's stiffness times its size
ROUNDING = 4.0 * np.finfo(float).eps
#: a step is halved at most this many times
HALVINGS = 10
#: a step is tested when it turns by more than TURN (rad) from the one before or the iteration moves its predicted end by more
#: than MOVED times its length; the state halfway must then lie within HALFWAY times its length from its middle
TURN, MOVED, HALFWAY = np.pi / 6, 0.5, 0.25
#: a step shorter than this fraction of the shell's size is rounding: a shell that its temperature cannot move has no direction
STILL = 1e-13
#: iterations at which the arc length stays the same
DESIRED = 4
#: largest angle (rad) between the chord of a step and the path's tangent at either end, load factor included
CHORD = 0.25
#: a state came back when it lies within RETURN times its step from a state at least GAP before it, and the path was LEFT
#: times that step away in between
RETURN, LEFT, GAP = 0.25, 5.0, 3
#: the length of a step is the root mean square, over the points, of the vertices' displacement and of the rotations times
#: this fraction of the shell's size
ARM = 0.1
#: unknowns up to which negative eigenvalues are counted densely when the factorization cannot count them
DENSE = 2500


class Failed(Exception):
    """A step that cannot be completed; its text says why."""


class State:
    __slots__ = ("y", "level", "force", "rate", "count", "certain", "iterations", "moved", "weighted", "known")


class Equilibrium:
    """The equilibrium of one shell: its unknowns y (6 (N + E),) at a load factor."""

    def __init__(self, geo, facets, load, given, held, size):
        self.geo, self.facets, self.size = geo, facets, size
        self.n = len(load)
        self.held = held.copy()
        self.held[facets.unused] = True
        self.own = np.flatnonzero(~self.held)
        self.rows, self.cols = np.repeat(facets.dofs, 36, axis=1).ravel(), np.tile(facets.dofs, (1, 36)).ravel()
        self.drive(load, given, facets.h, None)
        # a step's length: the displacements of the vertices and all rotations times an arm, as a mean over the points
        weight = np.ones((geo.n_p2, 6))
        weight[len(geo.nodes3):, :3] = 0.0
        weight[:, 3:] = ARM * size
        self.weight = weight.ravel() / np.sqrt(geo.n_p2)
        k = np.abs(facets.k)
        # rounding of the facets' forces: their stiffness times the rounding of positions and rotations
        side = np.linalg.norm(facets.sides, axis=2).max(axis=1)[:, None]
        entries = np.concatenate([k[:, 15:27, 15:27].sum(axis=2) * side, k[:, 3:15, 3:15].sum(axis=2),
                                  k[:, 27:33, 27:33].sum(axis=2)], axis=1)
        self.floor = ROUNDING * float(np.sqrt((entries[:, :12] ** 2).sum()))
        self.turn_floor = ROUNDING * float(np.sqrt((entries[:, 12:] ** 2).sum()))

    def assemble(self, elements):
        return np.bincount(self.facets.dofs.ravel(), elements.ravel(), self.n)

    def drive(self, load, given, heat, growing_heat):
        """What a load factor scales: ``load`` and the held values ``given``, or with ``growing_heat`` the local forces of the
        temperatures; ``heat`` acts in full."""
        self.load, self.given, self.heat, self.growing_heat = load, given, heat, growing_heat

    def linearize(self, y, level):
        """Forces without the load, the stiffness on the unknowns that are not held, and the unbalanced force that a unit of
        the load factor adds there."""
        facets, own = self.facets, self.own
        facets.h = self.heat if self.growing_heat is None else self.heat + level * self.growing_heat
        force, stiffness = facets.evaluate(y)
        k = sp.csr_matrix((stiffness.ravel(), (self.rows, self.cols)), shape=(self.n, self.n))[own]
        rate = self.load[own] - (k @ self.given if np.any(self.given) else 0.0)
        if self.growing_heat is not None:
            rate = rate + self.assemble(facets.evaluate(y, push=self.growing_heat)[0])[own]
        return self.assemble(force), k[:, own].tocsc(), rate

    def begin(self, start):
        """Called before a state is sought from ``start``."""

    def finish(self, state, factor):
        """Called with every state that was found and the factorized stiffness there: sets its ``count``."""
        state.count, state.certain = factor.negative(), factor.certain

    def spread(self, values, given):
        """The change of all unknowns with ``values`` on those that are not held."""
        out = given.copy()
        out[self.own] += values
        return out

    def length(self, change):
        return float(np.linalg.norm(self.weight * change))


def _cycles(p):
    seen, count = np.zeros(len(p), dtype=bool), 0
    for i in range(len(p)):
        if not seen[i]:
            count += 1
            while not seen[i]:
                seen[i], i = True, p[i]
    return count


class Factor:
    """A symmetric sparse matrix, factorized without leaving its diagonal so that the pivots count its negative
    eigenvalues; if that is not possible, by any pivots."""

    def __init__(self, k):
        self.k = k
        d = np.abs(k.diagonal())
        if np.any(d == 0) or not np.all(np.isfinite(d)):
            d = np.where((d == 0) | ~np.isfinite(d), 1.0, d)
        self.s = 1.0 / np.sqrt(d)
        scale = sp.diags(self.s)
        self.scaled = (scale @ k @ scale).tocsc()
        self.lu, self.count, self.certain = None, None, True
        try:
            lu = spla.splu(self.scaled, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True})
            pivots = lu.U.diagonal()
            if np.array_equal(lu.perm_r, lu.perm_c) and np.abs(pivots).min() > 1e-14:
                self.lu, self.count = lu, int((pivots < 0).sum())
                probe = np.ones(len(d))
                if np.linalg.norm(self.scaled @ lu.solve(probe) - probe) > 1e-6 * np.sqrt(len(d)):
                    self.lu = None
        except RuntimeError:
            pass
        if self.lu is None:
            self.count = None
            try:
                self.lu = spla.splu(self.scaled)
            except RuntimeError:
                raise Failed("the stiffness is singular") from None

    def solve(self, b):
        x = self.lu.solve(self.s * b)
        x += self.lu.solve(self.s * b - self.scaled @ x)
        x = self.s * x
        if not np.all(np.isfinite(x)):
            raise Failed("the stiffness is singular")
        return x

    def sign(self):
        """The sign of the determinant of the matrix, symmetric or not."""
        if self.count is not None:
            return 1 - 2 * (self.count % 2)
        turns = [np.argsort(p) for p in (self.lu.perm_r, self.lu.perm_c)]
        swaps = sum(len(p) - _cycles(p) for p in turns)
        return int(1 - 2 * ((swaps + int((self.lu.U.diagonal() < 0).sum())) % 2))

    def negative(self):
        if self.count is None:
            n = self.scaled.shape[0]
            if n <= DENSE:
                self.count = int((la.eigvalsh(self.scaled.toarray(), check_finite=False) < 0).sum())
            else:
                values = spla.eigsh(self.scaled, k=20, sigma=0.0, which="LM", return_eigenvectors=False,
                                    v0=np.random.default_rng(0).standard_normal(n), **arpack_rng("eigsh"))
                self.count, self.certain = int((values < 0).sum()), False         # only those nearest zero were seen
        return self.count


def solve_state(shell, start, change, level, *, arc=None, control=None):
    """Newton from ``start`` with the first guess ``start.y + change`` at the load factor ``level``: at that load factor, or
    with ``arc`` at that length of the step (then the load factor is found too), or where ``control()`` vanishes: it gives,
    after every linearization, what is missing, its slope by the unknowns and the size it must fall below."""
    shell.begin(start)
    y0 = start.y
    guess = change.copy()
    y = y0 + change
    y[shell.held] = level * shell.given[shell.held]
    own = shell.own
    try:
        last = np.inf
        for iteration in range(MOST_ITERATIONS + 1):
            total, k, rate = shell.linearize(y, level)
            factor = Factor(k)
            left = level * shell.load[own] - total[own]
            correction = shell.spread(factor.solve(left), np.zeros(shell.n))
            along = shell.spread(factor.solve(rate), shell.given)
            step = y - y0
            w = shell.weight ** 2
            by = 0.0
            if arc is not None:
                off = 0.5 * (float(step @ (w * step)) - arc ** 2)
                slant = float(step @ (w * along))
                if slant == 0.0:
                    raise Failed("the step is square to the path")
                by = -(off + float(step @ (w * correction))) / slant
            elif control is not None:
                off, gradient, near = control()
                slant = float(gradient @ along)
                if slant == 0.0:
                    raise Failed("the step is square to the path")
                by = -(off + float(gradient @ correction)) / slant
            moved = correction + by * along
            size = shell.length(moved)
            scale = max(shell.length(step), arc or 0.0)
            turning = own % 6 >= 3
            settled = np.linalg.norm(left[~turning]) <= shell.floor and np.linalg.norm(left[turning]) <= shell.turn_floor \
                and (arc is None or abs(off) <= 1e-6 * arc ** 2) and (control is None or abs(off) <= near)
            # below the rounding of the forces the corrections stop shrinking: that state is as good as any
            if iteration and (size <= CORRECTION * scale or settled and size > 0.1 * last) or settled and scale == 0.0:
                if scale > 0.0:
                    # the last correction still counts in the forces of a thin shell; the stiffness no longer changes
                    y, level = y + moved, level + by
                    y[shell.held] = level * shell.given[shell.held]
                    if shell.growing_heat is not None:
                        shell.facets.h = shell.heat + level * shell.growing_heat
                    total = shell.assemble(shell.facets.evaluate(y, stiffness=False)[0])
                    step = y - y0
                out = State()
                out.y, out.level, out.force, out.rate = y, level, total, along
                out.iterations = iteration
                out.moved = shell.length(step - guess)
                out.weighted = shell.weight * along
                shell.finish(out, factor)
                return out
            if not np.isfinite(size) or iteration and size > 1e3 * scale:
                raise Failed("the iteration diverged")
            if iteration >= ITERATIONS and size > SHRINKING * last:
                break
            last = size
            y = y + moved
            level += by
            y[shell.held] = level * shell.given[shell.held]
    except _co.TooFar as stop:
        raise Failed(str(stop)) from None
    raise Failed(f"no equilibrium after {iteration} iterations")


def halfway(shell, a, c, by_load):
    """True when the state halfway from a to c lies near the middle of the two."""
    step = c.y - a.y
    whole = shell.length(step)
    if whole == 0.0:
        return True
    try:
        m = solve_state(shell, a, 0.5 * step, 0.5 * (a.level + c.level), arc=None if by_load else 0.5 * whole)
    except Failed:
        return False
    return shell.length(m.y - 0.5 * (a.y + c.y)) <= HALFWAY * whole


def along_path(base, a, c, step, sense):
    """True when the step from a to c leaves along the tangent at a, in the sense ``sense`` of the load factor there, and
    arrives along the tangent at c. ``base``: the length that a load factor of 1 moves the shell at the start; with it load
    factors count as lengths, so a step cannot turn back on itself or leap over a limit point unseen."""
    chord = np.append(step, (c.level - a.level) * base)
    size = np.linalg.norm(chord)
    if size == 0.0:
        return True
    for state, sign in ((a, sense), (c, 1.0 if float(c.weighted @ step) >= 0 else -1.0)):
        tangent = sign * np.append(state.weighted, base)
        if float(chord @ tangent) < np.cos(CHORD) * size * np.linalg.norm(tangent):
            return False
    return True


def continuous(shell, before, a, c, by_load):
    """The continuity test of a step from a to c (``before``: the state before a)."""
    step = shell.weight * (c.y - a.y)
    size = np.linalg.norm(step)
    suspect = c.moved > MOVED * size
    if before is not None and not suspect and size > 0:
        last = shell.weight * (a.y - before.y)
        width = np.linalg.norm(last)
        suspect = width > 0 and float(step @ last) < np.cos(TURN) * size * width
    return not suspect or halfway(shell, a, c, by_load)


class Path:
    def __init__(self, shell, start):
        self.shell, self.states, self.unsure = shell, [start], []
        self.base = float(np.linalg.norm(start.weighted))
        self.came_back = None
        self.beyond = None                                  # the nearest state found behind a bifurcation ahead
        self.by_load = False                                # whether given load factors are solved

    def _taken(self, attempt, amount, smallest, by_load, sense):
        """The end of the longest step, halving ``amount`` down to ``smallest``, that converges, is continuous and passes no
        bifurcation. A slightly imperfect shell bends sharply where the perfect one bifurcates, and a longer step would leave
        it for the unbuckled shape; a true bifurcation is passed by the smallest step, which places it."""
        before = self.states[-2] if len(self.states) > 1 else None
        kept, reason = None, ""
        while True:
            try:
                c = attempt(amount)
                if self.kind(self.states[-1], c) in ("bifurcation", "both"):
                    kept, reason, self.beyond = c, "", c
                    if abs(amount) * 0.5 < abs(smallest):
                        a = self.states[-1]                         # a leap past a limit point changes the count as well
                        step = self.shell.weight * (c.y - a.y)
                        return c, amount, np.linalg.norm(step) <= STILL * self.shell.size or \
                            along_path(self.base, a, c, step, sense) and halfway(self.shell, a, c, by_load)
                    amount *= 0.5
                    continue
                a = self.states[-1]
                step = self.shell.weight * (c.y - a.y)
                if np.linalg.norm(step) <= STILL * self.shell.size:
                    return c, amount, True
                if along_path(self.base, a, c, step, sense) and continuous(self.shell, before, a, c, by_load):
                    return c, amount, True
                kept, reason = c, "the step left its branch"
            except Failed as failed:
                kept, reason = None, str(failed)
            if abs(amount) * 0.5 < abs(smallest):
                break
            amount *= 0.5
        a, c = self.states[-1], self.beyond
        if kept is None and c is not None and c.count != a.count and (c.level - a.level) * sense > 0:
            # beside the bifurcation nothing converges: step over it, which may also be a leap past a limit point
            return c, amount, along_path(self.base, a, c, self.shell.weight * (c.y - a.y), sense)
        if kept is None:
            raise Failed(f"{reason}, after the step was halved to {abs(amount):.3g} of its measure")
        return kept, amount, False

    def add(self, state, sure):
        if state.count != self.states[-1].count:
            self.beyond = None
        self.states.append(state)
        if not (sure and state.certain):
            self.unsure.append(len(self.states) - 1)

    def look_back(self):
        """Note once when the newest state of a path by arc length is one that the path has already been at and left."""
        i, states = len(self.states) - 1, self.states
        if self.came_back is not None or i < GAP:
            return
        weight, new = self.shell.weight, states[i]

        def distance(a, b):
            return np.hypot(np.linalg.norm(weight * (a.y - b.y)), (a.level - b.level) * self.base)

        step = np.linalg.norm(weight * (new.y - states[i - 1].y))
        for j in range(i - GAP + 1):
            old = states[j]
            if abs(new.level - old.level) * self.base <= RETURN * step and distance(new, old) <= RETURN * step \
                    and any(distance(state, old) >= LEFT * step for state in states[j + 1:i]):
                self.came_back = i, j
                return

    def arc(self, first, largest, stop_level, stop_at, limit):
        """Follow the path by arc length from the load factor increment ``first``. ``largest``: (largest step, whether it also
        bounds the first)."""
        shell = self.shell
        a = self.states[-1]
        rate = shell.length(a.rate)
        if rate == 0.0:
            raise Failed("the load moves nothing")
        ds, (longest, strict) = first * rate, largest
        ds, longest = (min(ds, longest), longest) if strict else (ds, max(ds, longest))
        smallest = ds * 0.5 ** HALVINGS
        previous = None
        while len(self.states) <= limit:
            a = self.states[-1]
            size = np.linalg.norm(a.weighted)
            if previous is None:
                sense = -1.0 if stop_level is not None and stop_level < 0 else 1.0
            else:
                sense = np.sign(float(previous @ a.weighted)) or 1.0

            def attempt(length, a=a, size=size, sense=sense):
                by = sense * length / size
                return solve_state(shell, a, by * a.rate, a.level + by, arc=length)

            c, taken, sure = self._taken(attempt, ds, min(smallest, ds), False, sense)
            landed = None
            if stop_level is not None and (a.level - stop_level) * (c.level - stop_level) <= 0 and a.level != stop_level:
                part = (stop_level - a.level) / (c.level - a.level)
                try:
                    landed = solve_state(shell, a, part * (c.y - a.y), stop_level)
                except Failed:
                    landed = None
                if landed is not None and shell.length(landed.y - a.y) > 1.5 * taken:
                    landed = None
                if landed is None and taken > smallest:
                    ds = 0.5 * taken
                    continue
                name = "stop_load_factor"
            if landed is None and stop_at is not None:
                dof, target = stop_at
                if (a.y[dof] - target) * (c.y[dof] - target) <= 0 and a.y[dof] != target:
                    landed, name = self._land(attempt, a, c, taken, dof, target), "stop_displacement"
            if landed is not None:
                self.add(landed, sure)
                return name
            self.add(c, sure)
            self.look_back()
            previous = shell.weight * (c.y - a.y)
            # a step that had to be shortened is not lengthened at once
            ds = min(taken * min(max(np.sqrt(DESIRED / max(c.iterations, 1)), 0.5), 1.0 if taken < ds else 2.0), longest)
        return "step_limit"

    def _land(self, attempt, a, c, taken, dof, target):
        low, high, below, above = 0.0, taken, a.y[dof] - target, c.y[dof] - target
        state = c
        for _ in range(40):
            if abs(state.y[dof] - target) <= 1e-9 * max(abs(target), abs(c.y[dof] - a.y[dof])):
                break
            middle = low + (high - low) * min(max(below / (below - above), 0.05), 0.95)
            try:
                state = attempt(middle)
            except Failed:
                break
            value = state.y[dof] - target
            if value * below > 0:
                low, below = middle, value
            else:
                high, above = middle, value
        return state

    def levels(self, levels):
        """Solve at given load factors, in shorter steps where needed."""
        shell, self.by_load = self.shell, True
        for target in levels:
            step = target - self.states[-1].level
            smallest = abs(step) * 0.5 ** HALVINGS
            while True:
                a = self.states[-1]
                rest = target - a.level
                if abs(rest) <= 1e-12 * max(abs(target), 1e-300):
                    break
                amount = rest if abs(step) >= abs(rest) * (1 - 1e-9) else step

                def attempt(by, a=a, rest=rest):
                    return solve_state(shell, a, by * a.rate, target if by == rest else a.level + by)

                c, taken, sure = self._taken(attempt, amount, smallest, True, float(np.sign(rest)))
                self.add(c, sure)
                step = taken if abs(taken) < abs(amount) else 2.0 * taken
        return "load_factors"

    def kind(self, a, c):
        """The kind of critical point between two states next to each other, or None."""
        if a.count == c.count:
            return None
        step = self.shell.weight * (c.y - a.y)
        if np.linalg.norm(step) <= STILL * self.shell.size or float(step @ a.weighted) * float(step @ c.weighted) >= 0:
            return "bifurcation"
        return "limit" if abs(a.count - c.count) == 1 else "both"

    def critical(self):
        """(kind, step, load factors, counts) of every change of the number of negative eigenvalues."""
        moves = self.base > STILL * self.shell.size
        return tuple(("limit or bifurcation" if self.by_load and moves else self.kind(a, c), i, (float(a.level), float(c.level)),
                      (a.count, c.count)) for i, (a, c) in enumerate(zip(self.states[:-1], self.states[1:])) if a.count != c.count)


def state_at(y, level):
    state = State()
    state.y, state.level = y, level
    return state


def numbers(name, value, *, above=None):
    refuse_text(name, value)
    if contains_live(value):
        raise TypeError(f"{name}: solve_laminated_shell_path takes NumPy or Python numbers (no JAX or PyTorch values)")
    v = np.asarray(value, dtype=float)
    if not np.all(np.isfinite(v)) or above is not None and not np.all(v > above):
        raise ValueError(f"{name} must be finite" + ("" if above is None else f" and above {above:g}"))
    return v


def scalar(name, value, *, above=None):
    v = numbers(name, value, above=above)
    if v.shape != ():
        raise ValueError(f"{name} must be one number")
    return float(v)


def edge_supports(geo, fixed):
    """How supports hold the edge midpoints: (``axes`` (E, 3, 2) the two directions of the shifts, ``held`` (6 (N + E),) and
    ``given``, both on the path's unknowns, and [(edge, shift, component, part)]: the held shifts, the held component that lies
    most along each and which components are held).

    A support fixes displacement components of a midpoint. In the undeformed plane of the edge it then holds the shifts that
    would move one of them, and it keeps doing so in that plane when the edge turns. The part along the normal follows the
    vertices, which the support holds too. Of the force on a held shift, which turns with the edge, the support takes the held
    components; the vertices pass on the rest (as in galerkin.shell._through_inclined_edge)."""
    nn, points = len(geo.nodes3), geo.p2_points()
    along = geo.nodes3[geo.edges[:, 1]] - geo.nodes3[geo.edges[:, 0]]
    along /= np.linalg.norm(along, axis=1)[:, None]
    axes = np.stack([along, np.cross(geo.edge_normal, along)], axis=2)
    held, given = np.zeros((len(points), 6), dtype=bool), np.zeros((len(points), 6))
    for dof, value in fixed.items():
        held[dof // 6, dof % 6], given[dof // 6, dof % 6] = True, value
    carried = []
    for e in np.flatnonzero(held[nn:, :3].any(axis=1)):
        m, (a, b) = nn + e, geo.edges[e]
        components = np.flatnonzero(held[m, :3])
        bulge = given[m, components] - 0.5 * (given[a, components] + given[b, components])
        left, size, right = np.linalg.svd(axes[e][components], full_matrices=True)
        rank = int((size > 1e-9).sum())
        axes[e] = axes[e] @ right.T                                         # the held shifts first
        held[m, :3], given[m, :3] = [rank > 0, rank > 1, False], 0.0
        given[m, :rank] = (left.T @ bulge)[:rank] / size[:rank]
        for i in range(rank):
            carried.append((e, i, components[np.abs(axes[e][components, i]).argmax()], np.isin(np.arange(3), components)))
    return axes, held.ravel(), given.ravel(), carried


def displacement_stop(stop_displacement, vertices):
    """(unknown, value) of a ``stop_displacement``, or None."""
    if stop_displacement is None:
        return None
    if isinstance(stop_displacement, (str, bytes)) or not isinstance(stop_displacement, Sequence) \
            or len(stop_displacement) != 3:
        raise ValueError('stop_displacement must be (vertex, "ux" | "uy" | "uz", metres)')
    vertex, component, value = stop_displacement
    if isinstance(vertex, bool) or not isinstance(vertex, (int, np.integer)) or not 0 <= vertex < vertices \
            or component not in ("ux", "uy", "uz"):
        raise ValueError('stop_displacement must name a vertex of the mesh and "ux", "uy" or "uz"')
    return 6 * int(vertex) + ("ux", "uy", "uz").index(component), scalar("stop_displacement", value)


def loads_and_holds(mesh, geo, gauge_pressure, traction, force, held, prescribed, held_vertices, caller):
    """The load (6 (N + E),) at load factor 1, which unknowns are held and at what values, and the fixed components
    {unknown: value} with their owners {unknown: tag or vertex}."""
    nn, npts = len(geo.nodes3), geo.n_p2
    if gauge_pressure is not None:
        _sh.check_orientation(geo)
    surface = _sh.surface_load(geo, gauge_pressure, traction)
    if force is not None and not isinstance(force, Mapping):
        raise ValueError(f"force must be a mapping {{vertex: (Fx, Fy, Fz)}}, not {type(force).__name__}")
    for v, value in (force or {}).items():
        if not (isinstance(v, (int, np.integer)) and not isinstance(v, bool) and 0 <= v < nn):
            raise ValueError(f"force: {v!r} is not a vertex index of the mesh")
        value = numbers("force", value)
        if value.shape != (3,):
            raise ValueError(f"force[{int(v)}] must be (Fx, Fy, Fz)")
        surface[int(v)] += value
    load = np.zeros((npts, 6))
    load[:nn, :3] = surface
    _, fixed, owner = _sh.constraint_rows(mesh, geo, held, prescribed, held_vertices)
    _sh.check_rigid(geo, fixed)
    index = np.fromiter(fixed.keys(), dtype=int, count=len(fixed))
    given, is_held = np.zeros(6 * npts), np.zeros(6 * npts, dtype=bool)
    given[index], is_held[index] = np.fromiter(fixed.values(), dtype=float, count=len(fixed)), True
    if np.any(load) and np.any(given):
        raise ValueError(f"{caller} scales either loads or nonzero prescribed values, not both")
    if not np.any(load.ravel()[~is_held]) and not np.any(given):
        raise ValueError(f"{caller} needs a load or a nonzero prescribed value to scale")
    return load.ravel(), is_held, given, fixed, owner


def support_totals(shell, states, moved, owner, carried):
    """({tag or vertex: (S, 3)} force, the same of moments about the origin) that the supports exert on the deformed shell.
    ``moved`` (S, N + E, 3): the displacements; ``owner`` and ``carried``: from ``loads_and_holds`` and ``edge_supports``."""
    geo, points, count, nn = shell.geo, shell.facets.points, len(states), len(shell.geo.nodes3)
    y = np.array([s.y for s in states]).reshape(count, -1, 6)
    names = list(dict.fromkeys(owner.values()))
    dofs = np.fromiter(owner.keys(), dtype=int, count=len(owner))
    whose = np.array([names.index(v) for v in owner.values()], dtype=int)
    force, about = {n: np.zeros((count, 3)) for n in names}, {n: np.zeros((count, 3)) for n in names}
    for i, state in enumerate(states):
        support = state.force - state.level * shell.load
        shifts = support.reshape(-1, 6)[nn:, :3].copy()
        support.reshape(-1, 6)[nn:, :3] = 0.0
        x = points + moved[i]
        back = np.linalg.inv(_co.spin(y[i, :, 3:]))
        for j, name in enumerate(names):
            part = np.zeros(shell.n)
            mine = dofs[whose == j]
            part[mine] = support[mine]
            part = part.reshape(-1, 6)
            force[name][i] = part[:, :3].sum(axis=0)
            about[name][i] = np.cross(x, part[:, :3]).sum(axis=0) + np.einsum("pba,pb->a", back, part[:, 3:])
        # the force on a held shift acts in the middle of its edge; the vertices took it on in halves
        turned = _co.rotation(y[i, nn:, 3:]) @ shell.facets.axes if carried else None
        for e, k, c, taken in carried:
            pull, ends = shifts[e, k] * np.where(taken, turned[e, :, k], 0.0), geo.edges[e]
            for point, f, at in ((nn + e, pull, x[ends].mean(axis=0)), *((v, -0.5 * pull, x[v]) for v in ends)):
                for j in np.flatnonzero(f):                               # each component to the side that holds it there
                    name, part = owner.get(6 * point + j, owner[6 * point + c]), f * (np.arange(3) == j)
                    force[name][i] += part
                    about[name][i] += np.cross(at, part)
    return force, about
