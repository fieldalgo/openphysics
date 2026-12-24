# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The elastic path of a laminated shell with large displacements and rotations, through buckling.

Import this submodule explicitly; docs/packages/galerkin/shell_path.md holds the contract. The facets of galerkin.shell
follow the motion of the shell (corotational; strains stay small). The loads or the prescribed values grow with a load
factor, by arc length through limit points or by given load factors; temperatures are held.

Every state carries the number of negative eigenvalues of its stiffness: 0 means that the state is stable, more that a real
shell has left the path before it. A perfect shell under a perfect load does not leave its symmetric path by itself: give it
an imperfection (``imperfect_mesh``) to follow the buckled shape.

SI units, keyword-only registry names. JAX or PyTorch values raise TypeError.
"""
from __future__ import annotations

import warnings
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from . import _laminate_common
from . import _shell_corotational as _co
from . import shell as _sh
from ._plate_common import bending_operator
from ._public import ResultSurface, refuse_text
from .core.checks import contains_live
from .core.eigen import arpack_rng
from .mesh import ShellMesh

__all__ = ["ShellPath", "ShellCriticalPoint", "ShellPathWarning", "imperfect_mesh", "solve_laminated_shell_path"]

#: a Newton correction below this fraction of the step ends the iteration, and at most this many iterations
CORRECTION, ITERATIONS = 1e-8, 14
#: unbalanced force at the level of rounding: this many units of rounding of each facet's stiffness times its size
ROUNDING = 4.0 * np.finfo(float).eps
#: a step is halved at most this many times
HALVINGS = 10
#: a step is tested when it turns by more than TURN (rad) from the one before or the iteration moves its predicted end by more
#: than MOVED times its length; the state halfway must then lie within HALFWAY times its length from its middle
TURN, MOVED, HALFWAY = np.pi / 6, 0.5, 0.25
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
#: limits that bring a warning: strain, and rotation of a point against its facet (rad)
STRAIN, RELATIVE = 0.02, 0.1
#: unknowns up to which negative eigenvalues are counted densely when the factorization cannot count them
DENSE = 2500


class ShellPathWarning(UserWarning):
    """The path is unstable, unsure, incomplete or outside the range of the theory."""


@dataclass(frozen=True)
class ShellCriticalPoint(ResultSurface):
    """A point of the path where its number of negative eigenvalues changes, between two states ``step`` and ``step`` + 1.

    ``kind``: "limit" (the load factor turns), "bifurcation" (it does not: another shape branches off), or "both".
    ``load_factors``: those of the two states; ``negative_eigenvalue_counts`` before and after."""
    UNITS = MappingProxyType({"load_factors": "1"})
    BASIS = "3d"

    kind: str
    step: int
    load_factors: tuple
    negative_eigenvalue_counts: tuple


@dataclass(frozen=True)
class ShellPath(ResultSurface):
    """The states of a path (S, the first at load factor 0), points as in galerkin.shell.ShellResult: vertices, then the
    midpoints of ``edges``.

    ``displacement`` and ``rotation`` (S, N + E, 3) in global axes, the rotation as one rotation vector.
    ``negative_eigenvalue_count`` (S,): 0 where the state is stable, else the path is one that a real shell has left.
    ``critical_points``: every change of it. ``unstable_from``: the load factor of the first unstable state, or None.
    ``unsure_steps``: steps (by their end) that kept failing the continuity test: the path may have changed branch there.
    ``came_back``: (state, earlier state) where the path first returned to a state it had left, or None.
    ``highest_stable_load_factor``: the largest load factor before the first unstable state.

    ``membrane_force_per_width``, ``moment_per_width`` and ``shear_force_per_width`` (S, T, 3 or 2) are at the centroids in
    each facet's turned frame; ``support_force`` {tag or vertex: (S, 3)} is what a support exerts on the shell and
    ``support_moment`` its moment about the origin, both on the deformed shell. ``strain_energy`` (S,) leaves out the
    constant energy of a fully held shell at its temperatures. ``largest_strain`` and ``largest_facet_rotation`` (S,) tell how
    far the theory is stretched: small strain, and small rotation of a point against its facet.

    ``end``: "stop_load_factor", "stop_displacement", "load_factors" (all solved), "step_limit" or "not_converged";
    ``end_reason`` in words."""
    UNITS = MappingProxyType({"load_factor": "1", "displacement": "m", "rotation": "rad", "membrane_force_per_width": "N/m",
                              "moment_per_width": "N", "shear_force_per_width": "N/m", "support_force": "N",
                              "support_moment": "N m", "strain_energy": "J", "largest_strain": "1",
                              "largest_facet_rotation": "rad", "unstable_from": "1", "highest_stable_load_factor": "1"})
    BASIS = "3d"
    PER_DEPTH_KIND = "forces"

    load_factor: np.ndarray
    displacement: np.ndarray
    rotation: np.ndarray
    edges: np.ndarray
    membrane_force_per_width: np.ndarray
    moment_per_width: np.ndarray
    shear_force_per_width: np.ndarray
    support_force: Mapping
    support_moment: Mapping
    strain_energy: np.ndarray
    negative_eigenvalue_count: np.ndarray
    critical_points: tuple
    unstable_from: float | None
    highest_stable_load_factor: float
    unsure_steps: tuple
    came_back: tuple | None
    largest_strain: np.ndarray
    largest_facet_rotation: np.ndarray
    end: str
    end_reason: str


def imperfect_mesh(mesh, *, displacement, imperfection_amplitude) -> ShellMesh:
    """The shell with its vertices moved along ``displacement`` (N or N + E, 3), such as a mode of
    galerkin.plate_shell_buckling, scaled so that the largest move is ``imperfection_amplitude`` (m). The new shape is free of
    stress."""
    refuse_text("displacement", displacement)
    refuse_text("imperfection_amplitude", imperfection_amplitude)
    if not isinstance(mesh, ShellMesh):
        raise ValueError("imperfect_mesh needs a galerkin.mesh.ShellMesh")
    shape, size = np.asarray(displacement, dtype=float), float(imperfection_amplitude)
    if shape.ndim != 2 or shape.shape[1] != 3 or len(shape) < len(mesh.nodes) or not np.all(np.isfinite(shape)):
        raise ValueError(f"displacement must be finite, of shape ({len(mesh.nodes)} vertices or more, 3)")
    shape = shape[:len(mesh.nodes)]
    largest = float(np.linalg.norm(shape, axis=1).max())
    if not np.isfinite(size) or largest == 0.0:
        raise ValueError("imperfection_amplitude must be finite and displacement not zero everywhere")
    return ShellMesh(mesh.nodes + shape * (size / largest), mesh.triangles, mesh.boundary_edges)


class _Failed(Exception):
    """A step that cannot be completed; its text says why."""


class _State:
    __slots__ = ("y", "level", "force", "rate", "count", "iterations", "moved", "weighted")


class _Shell:
    """The equilibrium of one shell: its unknowns y (6 (N + E),) at a load factor."""

    def __init__(self, geo, facets, load, given, held, size):
        self.geo, self.facets, self.load, self.given, self.size = geo, facets, load, given, size
        self.held = held
        self.n = len(load)
        self.rows, self.cols = np.repeat(facets.dofs, 36, axis=1).ravel(), np.tile(facets.dofs, (1, 36)).ravel()
        self.heat = facets.h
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

    def tie(self, y):
        """Put the midpoints on their chords; the followers' indices and the state."""
        f = self.facets
        normal = f.normals(y)
        which = f.follow(normal)
        e = np.arange(len(which))
        at = normal[e, which]
        if np.any(np.abs(at[f.tied]) < 1e-2):
            raise _co.TooFar("an edge at a support turned until its midpoint is no longer defined")
        y = y.copy()
        gap = f.gap(y, normal)
        y[(6 * (f.nodes + e) + which)[f.tied]] -= (gap / np.where(f.tied, at, 1.0))[f.tied]
        return y, which

    def linearize(self, y, which):
        """Unbalanced forces without the load, and the factorized stiffness on the independent unknowns."""
        force, stiffness, _, slope = self.facets.evaluate(y, follow=which)
        total = self.assemble(force)
        e = np.flatnonzero(self.facets.tied)
        own = ~self.held
        own[6 * (self.facets.nodes + e) + which[e]] = False
        own = np.flatnonzero(own)
        k = sp.csr_matrix((stiffness.ravel(), (self.rows, self.cols)), shape=(self.n, self.n))[own]
        rate = self.load[own] - (k @ self.given if np.any(self.given) else 0.0)
        k = k[:, own].tocsc()
        return total, own, k, rate, slope

    def spread(self, own, values, which, slope, given):
        """The change of all unknowns that goes with that of the independent ones (followers by the tie's slope)."""
        out = given.copy()
        out[own] += values
        f = self.facets
        change = np.einsum("tkj,tj->tk", slope, out[f.dofs])
        edge = f.geo.tri_edges.ravel()
        moved = np.zeros(len(which))
        moved[edge] = change.ravel()                                       # equal from both facets of an edge
        e = np.flatnonzero(f.tied)
        out[6 * (f.nodes + e) + which[e]] = moved[e]
        return out

    def length(self, change):
        return float(np.linalg.norm(self.weight * change))


class _Factor:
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
        self.lu, self.count = None, None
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
                raise _Failed("the stiffness is singular") from None

    def solve(self, b):
        x = self.lu.solve(self.s * b)
        x += self.lu.solve(self.s * b - self.scaled @ x)
        x = self.s * x
        if not np.all(np.isfinite(x)):
            raise _Failed("the stiffness is singular")
        return x

    def negative(self):
        if self.count is None:
            n = self.scaled.shape[0]
            if n <= DENSE:
                self.count = int((la.eigvalsh(self.scaled.toarray(), check_finite=False) < 0).sum())
            else:
                values = spla.eigsh(self.scaled, k=20, sigma=0.0, which="LM", return_eigenvectors=False,
                                    v0=np.random.default_rng(0).standard_normal(n), **arpack_rng("eigsh"))
                self.count = int((values < 0).sum())
        return self.count


def _solve_state(shell, start, change, level, *, arc=None):
    """Newton from ``start`` with the first guess ``start.y + change`` at the load factor ``level``: at that load factor, or
    with ``arc`` at that length of the step (then the load factor is found too)."""
    y0 = start.y
    guess = change.copy()
    y = y0 + change
    y[shell.held] = level * shell.given[shell.held]
    try:
        y, which = shell.tie(y)
        last = np.inf
        for iteration in range(ITERATIONS + 1):
            total, own, k, rate, slope = shell.linearize(y, which)
            factor = _Factor(k)
            left = level * shell.load[own] - total[own]
            correction = shell.spread(own, factor.solve(left), which, slope, np.zeros(shell.n))
            along = shell.spread(own, factor.solve(rate), which, slope, shell.given)
            step = y - y0
            w = shell.weight ** 2
            by = 0.0
            if arc is not None:
                off = 0.5 * (float(step @ (w * step)) - arc ** 2)
                slant = float(step @ (w * along))
                if slant == 0.0:
                    raise _Failed("the step is square to the path")
                by = -(off + float(step @ (w * correction))) / slant
            moved = correction + by * along
            size = shell.length(moved)
            scale = max(shell.length(step), arc or 0.0)
            turning = own % 6 >= 3
            settled = np.linalg.norm(left[~turning]) <= shell.floor and np.linalg.norm(left[turning]) <= shell.turn_floor \
                and (arc is None or abs(off) <= 1e-6 * arc ** 2)
            # below the rounding of the forces the corrections stop shrinking: that state is as good as any
            if iteration and (size <= CORRECTION * scale or settled and size > 0.1 * last) or settled and scale == 0.0:
                if scale > 0.0:
                    # the last correction still counts in the forces of a thin shell; the stiffness no longer changes
                    y, level = y + moved, level + by
                    y[shell.held] = level * shell.given[shell.held]
                    y, which = shell.tie(y)
                    total = shell.assemble(shell.facets.evaluate(y, stiffness=False, follow=which)[0])
                    step = y - y0
                out = _State()
                out.y, out.level, out.force, out.rate = y, level, total, along
                out.count, out.iterations = factor.negative(), iteration
                out.moved = shell.length(step - guess)
                out.weighted = shell.weight * along
                return out
            if not np.isfinite(size) or iteration and size > 1e3 * scale:
                raise _Failed("the iteration diverged")
            last = size
            y = y + moved
            level += by
            y[shell.held] = level * shell.given[shell.held]
            y, which = shell.tie(y)
    except _co.TooFar as stop:
        raise _Failed(str(stop)) from None
    raise _Failed(f"no equilibrium after {ITERATIONS} iterations")


def _halfway(shell, a, c, by_load):
    """True when the state halfway from a to c lies near the middle of the two."""
    step = c.y - a.y
    whole = shell.length(step)
    if whole == 0.0:
        return True
    try:
        m = _solve_state(shell, a, 0.5 * step, 0.5 * (a.level + c.level), arc=None if by_load else 0.5 * whole)
    except _Failed:
        return False
    return shell.length(m.y - 0.5 * (a.y + c.y)) <= HALFWAY * whole


def _along(base, a, c, step, sense):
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


def _continuous(shell, before, a, c, by_load):
    """The continuity test of a step from a to c (``before``: the state before a)."""
    step = shell.weight * (c.y - a.y)
    size = np.linalg.norm(step)
    suspect = c.moved > MOVED * size
    if before is not None and not suspect and size > 0:
        last = shell.weight * (a.y - before.y)
        width = np.linalg.norm(last)
        suspect = width > 0 and float(step @ last) < np.cos(TURN) * size * width
    return not suspect or _halfway(shell, a, c, by_load)


class _Path:
    def __init__(self, shell, start):
        self.shell, self.states, self.unsure = shell, [start], []
        self.base = float(np.linalg.norm(start.weighted))
        self.came_back = None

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
                    kept, reason = c, ""
                    if abs(amount) * 0.5 < abs(smallest):
                        return c, amount, True
                    amount *= 0.5
                    continue
                a = self.states[-1]
                step = self.shell.weight * (c.y - a.y)
                if _along(self.base, a, c, step, sense) and _continuous(self.shell, before, a, c, by_load):
                    return c, amount, True
                kept, reason = c, "the step left its branch"
            except _Failed as failed:
                kept, reason = None, str(failed)
            if abs(amount) * 0.5 < abs(smallest):
                break
            amount *= 0.5
        if kept is None:
            raise _Failed(f"{reason}, after the step was halved to {abs(amount):.3g} of its measure")
        return kept, amount, False

    def add(self, state, sure):
        self.states.append(state)
        if not sure:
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
        """Follow the path by arc length from the load factor increment ``first``."""
        shell = self.shell
        a = self.states[-1]
        rate = shell.length(a.rate)
        if rate == 0.0:
            raise _Failed("the load moves nothing")
        ds = first * rate
        longest, smallest = max(largest, ds), ds * 0.5 ** HALVINGS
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
                return _solve_state(shell, a, by * a.rate, a.level + by, arc=length)

            c, taken, sure = self._taken(attempt, ds, min(smallest, ds), False, sense)
            landed = None
            if stop_level is not None and (a.level - stop_level) * (c.level - stop_level) <= 0 and a.level != stop_level:
                part = (stop_level - a.level) / (c.level - a.level)
                try:
                    landed = _solve_state(shell, a, part * (c.y - a.y), stop_level)
                except _Failed:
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
            except _Failed:
                break
            value = state.y[dof] - target
            if value * below > 0:
                low, below = middle, value
            else:
                high, above = middle, value
        return state

    def levels(self, levels):
        """Solve at given load factors, in shorter steps where needed."""
        shell = self.shell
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
                    return _solve_state(shell, a, by * a.rate, target if by == rest else a.level + by)

                c, taken, sure = self._taken(attempt, amount, smallest, True, float(np.sign(rest)))
                self.add(c, sure)
                step = taken if abs(taken) < abs(amount) else 2.0 * taken
        return "load_factors"

    def kind(self, a, c):
        """The kind of critical point between two states next to each other, or None."""
        if a.count == c.count:
            return None
        step = self.shell.weight * (c.y - a.y)
        if float(step @ a.weighted) * float(step @ c.weighted) >= 0:
            return "bifurcation"
        return "limit" if abs(a.count - c.count) == 1 else "both"

    def critical(self):
        """The changes of the number of negative eigenvalues."""
        return tuple(ShellCriticalPoint(self.kind(a, c), i, (float(a.level), float(c.level)), (a.count, c.count))
                     for i, (a, c) in enumerate(zip(self.states[:-1], self.states[1:])) if a.count != c.count)


def _numbers(name, value, *, above=None):
    refuse_text(name, value)
    if contains_live(value):
        raise TypeError(f"{name}: solve_laminated_shell_path takes NumPy or Python numbers (no JAX or PyTorch values)")
    v = np.asarray(value, dtype=float)
    if not np.all(np.isfinite(v)) or above is not None and not np.all(v > above):
        raise ValueError(f"{name} must be finite" + ("" if above is None else f" and above {above:g}"))
    return v


def _tied(geo, held):
    """Edges whose midpoint keeps to its chord. Where supports hold most of the midpoint's normal, they take the tie's
    place."""
    free = ~held.reshape(-1, 6)[len(geo.nodes3):, :3]
    return (np.where(free, geo.edge_normal, 0.0) ** 2).sum(axis=1) > 0.25


def solve_laminated_shell_path(mesh, *, layers, material_axis, shear_correction_factor=5.0 / 6.0, gauge_pressure=None,
                               pressure_load=None, traction=None, force=None, temperature_change=None,
                               temperature_gradient=None, held=None, prescribed=None, held_vertices=None,
                               load_factors=None, first_load_factor_step=0.05, largest_step=None, stop_load_factor=1.0,
                               stop_displacement=None, step_limit=200) -> ShellPath:
    """Follow a laminated shell through large displacements and rotations, past limit points and buckling.

    ``layers``, ``material_axis``, loads, supports and temperatures as in galerkin.shell.solve_laminated_shell; one
    IsotropicPly is an isotropic shell. A load factor scales the loads or the prescribed values, not both; temperatures act in
    full from the start. All loads keep their direction and act on the undeformed area; a pressure needs
    ``pressure_load="fixed_direction"`` to say so. A held or prescribed rotation component is one of the rotation vector.

    Without ``load_factors`` the path is followed by arc length, first to the load factor ``first_load_factor_step``, then with
    steps up to ``largest_step`` (m; default: the thickness, or 1/200 of the shell's size if that is more), until
    ``stop_load_factor`` (None: no such stop),
    ``stop_displacement`` = (vertex, "ux" | "uy" | "uz", m) or ``step_limit`` steps. With ``load_factors`` it is solved at
    these, in shorter steps where needed; that cannot pass a limit point.

    Warns (``ShellPathWarning``) when the path becomes unstable, when a step may have changed branch, when it ends early and
    when strains or rotations exceed what the facets describe."""
    caller = "solve_laminated_shell_path"
    _sh.check_laminated(mesh, material_axis, (shear_correction_factor, gauge_pressure, traction, force, prescribed,
                                               temperature_change, temperature_gradient), caller)
    if gauge_pressure is not None and pressure_load != "fixed_direction":
        raise ValueError('a pressure keeps its direction here and does not follow the surface: say so with '
                         'pressure_load="fixed_direction"')
    if gauge_pressure is None and pressure_load is not None:
        raise ValueError("pressure_load goes with a gauge_pressure")
    section = _sh.layer_section(layers, shear_correction_factor)
    _laminate_common.require_expansion(layers, temperature_change, temperature_gradient)
    first = float(_numbers("first_load_factor_step", first_load_factor_step, above=0.0))
    if isinstance(step_limit, bool) or not isinstance(step_limit, (int, np.integer)) or step_limit < 1:
        raise ValueError("step_limit must be a positive integer")
    geo = _sh.ShellGeometry(mesh)
    nn, npts = len(geo.nodes3), geo.n_p2
    if load_factors is not None:
        if stop_displacement is not None:
            raise ValueError("stop_displacement belongs to a path by arc length: leave out load_factors")
        load_factors = np.atleast_1d(_numbers("load_factors", load_factors))
        if load_factors.ndim != 1 or len(load_factors) == 0 or np.any(np.diff(np.concatenate([[0.0], load_factors])) == 0):
            raise ValueError("load_factors must be a sequence, each different from the one before (the path starts at 0)")
    elif stop_load_factor is not None:
        stop_load_factor = float(_numbers("stop_load_factor", stop_load_factor))
        if stop_load_factor == 0.0:
            raise ValueError("stop_load_factor must not be zero, where the path starts")
    stop_at = None
    if stop_displacement is not None:
        if isinstance(stop_displacement, (str, bytes)) or not isinstance(stop_displacement, Sequence) \
                or len(stop_displacement) != 3:
            raise ValueError('stop_displacement must be (vertex, "ux" | "uy" | "uz", metres)')
        vertex, component, value = stop_displacement
        if isinstance(vertex, bool) or not isinstance(vertex, (int, np.integer)) or not 0 <= vertex < nn \
                or component not in ("ux", "uy", "uz"):
            raise ValueError('stop_displacement must name a vertex of the mesh and "ux", "uy" or "uz"')
        stop_at = 6 * int(vertex) + ("ux", "uy", "uz").index(component), float(_numbers("stop_displacement", value))

    c, s = _sh.material_rotation(geo, material_axis)
    a_t, b_t, d_t, s_t, thermal = _sh.facet_section(c, s, section)
    stiffness, shear = _sh.laminate_local_stiffness(geo, a_t, b_t, d_t, s_t)
    heated = temperature_change is not None or temperature_gradient is not None
    heat = _sh.thermal_load(geo, None, None, 0, thermal, temperature_change, temperature_gradient) if heated \
        else np.zeros((len(geo.tri), 33))
    if gauge_pressure is not None:
        _sh.check_orientation(geo)
    surface = _sh.surface_load(geo, gauge_pressure, traction)
    for v, value in (force or {}).items():
        if not (isinstance(v, (int, np.integer)) and not isinstance(v, bool) and 0 <= v < nn):
            raise ValueError(f"force: {v!r} is not a vertex index of the mesh")
        surface[int(v)] += _numbers("force", value).reshape(3)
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

    facets = _co.Facets(geo, stiffness, heat, _tied(geo, is_held), ~is_held)
    size = float(np.linalg.norm(np.ptp(geo.nodes3, axis=0)))
    largest = max(section[4], size / 200.0) if largest_step is None else float(_numbers("largest_step", largest_step, above=0.0))
    shell = _Shell(geo, facets, load.ravel(), given, is_held, size)
    path = _Path(shell, _heated_start(shell, heat if heated else None))
    reason = None
    try:
        if load_factors is not None:
            end = path.levels(load_factors)
        else:
            end = path.arc(first, largest, stop_load_factor, stop_at, int(step_limit))
    except _Failed as failed:
        end = "not_converged"
        reason = f"after load factor {path.states[-1].level:.6g}: {failed}"
    reason = reason or {"stop_load_factor": f"load factor {stop_load_factor} was reached",
                        "stop_displacement": "the displacement was reached", "load_factors": "all load factors were solved",
                        "step_limit": f"step_limit = {step_limit} steps were taken; the last load factor is "
                                      f"{path.states[-1].level:.6g}"}[end]
    return _result(path, owner, end, reason, (a_t, b_t, d_t, s_t, thermal, shear), section[4],
                   (temperature_change, temperature_gradient))


def _heated_start(shell, heat):
    """The state at load factor 0, with the temperatures brought up in steps."""
    zero = _State()
    zero.y, zero.level = np.zeros(shell.n), 0.0
    part, step = 0.0, 1.0
    if heat is None:
        return _solve_state(shell, zero, np.zeros(shell.n), 0.0)
    state = zero
    while part < 1.0:
        step = min(step, 1.0 - part)
        shell.facets.h = (part + step) * heat
        try:
            state = _solve_state(shell, state, np.zeros(shell.n), 0.0)
        except _Failed as failed:
            step *= 0.5
            if step < 0.5 ** HALVINGS:
                raise ValueError(f"the shell finds no equilibrium under its temperatures alone: {failed}") from None
            continue
        part += step
        step *= 2.0
    return state


def _result(path, owner, end, reason, sections, thickness, temperatures):
    shell, states = path.shell, path.states
    geo, facets = shell.geo, shell.facets
    a_t, b_t, d_t, s_t, thermal_t, shear = sections
    points, count = facets.points, len(states)
    centroid = np.full((1, 3), 1.0 / 3.0)
    operator, whitney = bending_operator(geo.p2_gradients(centroid))[:, 0], geo.whitney(centroid)[:, 0]
    dt, dg = (_sh.temperature_at(geo, 0.0 if v is None else v, name, centroid) for name, v in
              zip(("temperature_change", "temperature_gradient"), temperatures))
    n0, m0, ng, mg = thermal_t
    nt, mt = dt * n0 + dg * ng, dt * m0 + dg * mg
    half = 0.5 * thickness
    y = np.array([s.y for s in states]).reshape(count, -1, 6)
    level = np.array([s.level for s in states])
    ntri = len(geo.tri)
    membrane, moment, transverse = np.empty((count, ntri, 3)), np.empty((count, ntri, 3)), np.empty((count, ntri, 2))
    energy, strain, relative = np.empty(count), np.empty(count), np.empty(count)
    names = list(dict.fromkeys(owner.values()))
    dofs = np.fromiter(owner.keys(), dtype=int, count=len(owner))
    whose = np.array([names.index(v) for v in owner.values()], dtype=int)
    force, about = {n: np.zeros((count, 3)) for n in names}, {n: np.zeros((count, 3)) for n in names}
    for i, state in enumerate(states):
        _, _, d, _, _, relative[i] = facets.local(state.y)
        e = np.einsum("tai,ti->ta", operator, d[:, 15:27])
        k = np.einsum("tai,ti->ta", operator, d[:, 3:15])
        gamma = -np.einsum("ta,tac->tc", np.einsum("tai,ti->ta", shear, d[:, :15]), whitney)
        product = lambda m, v: np.einsum("tab,tb->ta", m, v)               # noqa: E731
        membrane[i] = product(a_t, e) - product(b_t, k) - nt
        moment[i] = product(b_t, e) - product(d_t, k) - mt
        transverse[i] = product(s_t, gamma)
        outer = np.concatenate([e - half * k, e + half * k])
        strain[i] = (np.abs(0.5 * (outer[:, 0] + outer[:, 1])) + 0.5 * np.hypot(outer[:, 0] - outer[:, 1], outer[:, 2])).max()
        energy[i] = float(np.einsum("ti,ti->", d, 0.5 * np.einsum("tij,tj->ti", facets.k, d) - facets.h))
        support = state.force - state.level * shell.load
        x = points + y[i, :, :3]
        back = np.linalg.inv(_co.spin(y[i, :, 3:]))
        for j, name in enumerate(names):
            part = np.zeros(shell.n)
            mine = dofs[whose == j]
            part[mine] = support[mine]
            part = part.reshape(-1, 6)
            force[name][i] = part[:, :3].sum(axis=0)
            about[name][i] = np.cross(x, part[:, :3]).sum(axis=0) + np.einsum("pba,pb->a", back, part[:, 3:])
    counts = np.array([s.count for s in states])
    critical = path.critical()
    unstable = np.flatnonzero(counts > 0)
    first = None if len(unstable) == 0 else int(unstable[0])
    stable = level[:first] if first is not None else level
    highest = float(stable.max()) if len(stable) else float("nan")
    _warn(path, end, reason, critical, first, level, counts, strain, relative)
    return ShellPath(level, y[:, :, :3].copy(), y[:, :, 3:].copy(), geo.edges.copy(), membrane, moment, transverse, force,
                     about, energy, counts, critical, None if first is None else float(level[first]), highest,
                     tuple(path.unsure), path.came_back, strain, relative, end, reason)


def _warn(path, end, reason, critical, first, level, counts, strain, relative):
    def say(text):
        warnings.warn(text, ShellPathWarning, stacklevel=4)

    if first is not None:
        near = [p for p in critical if p.step + 1 == first]
        text = (f"the path is unstable from load factor {level[first]:.6g} on ({counts[first]} negative eigenvalues"
                + (f", a {near[0].kind} between {near[0].load_factors[0]:.6g} and {near[0].load_factors[1]:.6g}" if near else "")
                + "): a real shell leaves it there, so a higher load factor on it is not a strength")
        if near and near[0].kind != "limit":
            text += ". To follow the buckled shape, give the shell an imperfection (imperfect_mesh)"
        say(text)
    if path.unsure:
        say(f"at steps {', '.join(map(str, path.unsure[:5]))} the path may have changed branch: the state halfway did not lie "
            "between the two ends even for the shortest step")
    if path.came_back is not None:
        i, j = path.came_back
        say(f"state {i} came back to state {j} (load factor {level[j]:.6g}) after the path had left it: it may have turned back "
            "onto itself, or the equilibrium path may be a closed loop. Compare with a smaller largest_step")
    if end in ("not_converged", "step_limit"):
        say(f"the path ended early, {reason}")
    if strain.max() > STRAIN:
        say(f"the largest strain is {strain.max():.3g}; the facets assume small strain (up to about {STRAIN:g})")
    if relative.max() > RELATIVE:
        say(f"a point turned by {relative.max():.3g} rad against its facet: refine the mesh there (below {RELATIVE:g})")
