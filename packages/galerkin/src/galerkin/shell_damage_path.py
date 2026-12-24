# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""NOT FOR LANDING: a study of laminated shells with large deflection whose plies soften, buckled or not.

Two of its registered claims were refuted: a crack through a bent shell did not cost its fracture energy, and the largest load of a
buckled plate changed more from 1.4 to 1 mm elements (0.10 %) than from 2 to 1.4 mm (0.01 %). By its registration it is not
offered for use. Many paths end before the load has dropped by half.

The shell is that of
galerkin.shell_path. Each ply softens as in galerkin.laminate_crack_band, with a fracture energy for each failure mode, but
smoothly instead of by teeth, and at its own strain across the thickness: a ply that bends may break on one face first.

The largest load is an upper estimate: delamination, transverse shear failure and the separation of stiffeners are not modelled,
and a crack that closes stays soft.

SI units, keyword-only registry names. JAX or PyTorch values raise TypeError.
"""
from __future__ import annotations

import warnings
from collections.abc import Mapping
from dataclasses import dataclass, fields, replace
from types import MappingProxyType, SimpleNamespace

import numpy as np

from . import _shell_corotational as _co
from . import _shell_path_steps as _steps
from . import laminate_crack_band as _band
from . import shell as _sh
from ._public import ResultSurface
from ._shell_ply_damage import FIBER, RESIDUAL, PlyDamage
from .laminate_crack_band import MODES, PlyFractureEnergy
from .shell_path import ShellCriticalPoint, ShellPathWarning

__all__ = ["DamagedShellPath", "ShellDamageExperimentalWarning", "solve_damaged_shell_path"]

#: no family may lose more of its stiffness in one step; the next step aims at AIM of it
LOSS, AIM = 0.2, 0.5
#: a step that spends more than this fraction of the elastic energy it changes is measured by what it spends
SPENDING = 0.1
#: most changes of the set of failing families with which ``ahead`` looks for one that agrees with its tangent
TURNS = 40
#: a step that fails is tried again as long as the longest of the last RECENT, and at RETRIES shorter lengths
RECENT, RETRIES = 25, 10
#: how closely a step that ends where a family starts to fail meets its strength, and the most tries
ONSET, TRIES = 1e-6, 12
#: largest part of a step's work that may be missing from the energy stored and spent: a step across a kink of the load misses more
BALANCE = 2e-3
#: a shell whose load over load factor falls below this fraction of the intact one has only residual stiffness left
BROKEN = 1e-2
#: a peak counts as passed when the load has fallen by this fraction below it
PASSED = 1e-3
#: the motion, as a fraction of the shell's size, with which ``ahead`` asks which indices rise
SMALL = 1e-6
#: limits that bring a warning: strain, and rotation of a point against its facet (rad)
STRAIN, RELATIVE = 0.02, 0.1
_EXPERIMENTAL = ("experimental: no experiment on a buckled panel was predicted with this method, and the flat method it extends was "
                 "16 to 32 % above tests of coupons with 6 and 10 mm holes. The largest load is an upper estimate: "
                 "delamination, transverse shear failure and the separation of stiffeners are not modelled (not for landing)")


class ShellDamageExperimentalWarning(UserWarning):
    """Every result with damage: an upper estimate that no experiment on a buckled panel has confirmed."""


@dataclass(frozen=True)
class DamagedShellPath(ResultSurface):
    """The states of a path (S, the first at load factor 0); points and rotations as in galerkin.shell_path.ShellPath.

    ``load_carried`` (S,) is the load factor under loads. With prescribed values it is the force that does their work, over that
    of the undamaged shell per load factor at the start. ``ultimate_load_factor`` is the load factor at its largest value and
    ``ultimate_load_carried`` that value, both None unless the path passed it. ``first_damage_load_factor`` and
    ``first_damage_load_carried``: the first state with damage, None without; ``first_damage_facet``,
    ``first_damage_ply``, ``first_damage_sublayer`` (counted within the ply) and ``first_damage_mode`` say where and how.

    ``external_work``, ``strain_energy`` and ``dissipated_energy`` (S,) in J; ``dissipated_energy_by_mode`` (S, 5) in the order
    of galerkin.laminate_crack_band.MODES. ``fiber_damage`` and ``matrix_damage`` (T, plies, sublayers): the lost fractions of
    stiffness at the end; ``fiber_damage_at_peak`` and ``matrix_damage_at_peak`` at the largest load.

    ``negative_eigenvalue_count`` (S,): of the stiffness with the damage held as it is. Above 0 the shell can buckle away without
    more damage. ``determinant_sign`` (S,): of the full tangent; where it changes, the load or the prescribed value turned, and
    under that control a real shell breaks there. ``stable`` (S,): the count is 0 and no such turn was passed.
    ``critical_points``: the changes of the count.

    ``largest_shear_force_per_width`` (S,) (N/m) and ``largest_shear_facet`` (S,): the largest transverse shear force, whose failure
    is not modelled. ``size_ratio``, ``strength_factor`` and ``lowered_facets`` as in galerkin.laminate_crack_band. ``unsure_steps``,
    ``came_back``, ``largest_strain``, ``largest_facet_rotation`` as in ShellPath.

    ``end``: "stop_load_factor", "stop_displacement", "load_drop", "collapse", "step_limit" or "not_converged"; ``end_reason`` in
    words."""
    UNITS = MappingProxyType({
        "load_factor": "1", "load_carried": "1", "displacement": "m", "rotation": "rad", "support_force": "N", "support_moment": "N m",
        "external_work": "J", "strain_energy": "J", "dissipated_energy": "J", "dissipated_energy_by_mode": "J", "fiber_damage": "1",
        "matrix_damage": "1", "fiber_damage_at_peak": "1", "matrix_damage_at_peak": "1", "ultimate_load_factor": "1",
        "ultimate_load_carried": "1", "first_damage_load_factor": "1", "first_damage_load_carried": "1",
        "largest_shear_force_per_width": "N/m", "size_ratio": "1", "strength_factor": "1", "largest_strain": "1",
        "largest_facet_rotation": "rad"})
    BASIS = "3d"
    PER_DEPTH_KIND = "forces"

    load_factor: np.ndarray
    load_carried: np.ndarray
    displacement: np.ndarray
    rotation: np.ndarray
    edges: np.ndarray
    support_force: Mapping
    support_moment: Mapping
    external_work: np.ndarray
    strain_energy: np.ndarray
    dissipated_energy: np.ndarray
    dissipated_energy_by_mode: np.ndarray
    fiber_damage: np.ndarray
    matrix_damage: np.ndarray
    fiber_damage_at_peak: np.ndarray | None
    matrix_damage_at_peak: np.ndarray | None
    ultimate_load_factor: float | None
    ultimate_load_carried: float | None
    first_damage_load_factor: float | None
    first_damage_load_carried: float | None
    first_damage_facet: int | None
    first_damage_ply: int | None
    first_damage_sublayer: int | None
    first_damage_mode: str | None
    negative_eigenvalue_count: np.ndarray
    determinant_sign: np.ndarray
    stable: np.ndarray
    critical_points: tuple
    largest_shear_force_per_width: np.ndarray
    largest_shear_facet: np.ndarray
    lowered_facets: int
    size_ratio: np.ndarray
    strength_factor: np.ndarray
    unsure_steps: tuple
    came_back: tuple | None
    largest_strain: np.ndarray
    largest_facet_rotation: np.ndarray
    end: str
    end_reason: str


class _Facets(_co.Facets):
    """Corotational facets whose local forces follow a damage law."""

    def __init__(self, geo, law, axes):
        super().__init__(geo, None, np.zeros((len(geo.tri), 33)), axes)
        self.law, self.before, self.failing, self.known, self.fixed = law, law.start(), None, None, None

    def respond(self, d, stiffness=True):
        if self.fixed is not None:                                           # the damage held as it is
            k = self.law.secant(self.fixed)
            return np.einsum("tij,tj->ti", k, d), k
        s, k, self.known = self.law.respond(d, self.before, stiffness=stiffness, failing=self.failing)
        self.known["energy"] = 0.5 * float(np.einsum("ti,ti->", s, d))
        return s, k


class _Shell(_steps.Equilibrium):
    def begin(self, start):
        self.facets.before = start.known["history"]

    def finish(self, state, factor):
        facets = self.facets
        known = dict(facets.known)
        known["release"] = facets.law.release(known)
        for name in ("strain", "spend"):
            known.pop(name, None)
        known["sign"] = factor.sign()
        facets.fixed = known["factors"]
        try:
            held = _steps.Factor(self.linearize(state.y, state.level)[1])
            state.count, state.certain = held.negative(), held.certain
        finally:
            facets.fixed = None
        state.known = known

    def spending(self, y):
        """The slope of the spent energy by all unknowns, after ``linearize``."""
        return self.assemble(self.facets.evaluate(y, push=self.facets.known["spend"])[0])


class _Path(_steps.Path):
    """Steps measured by their length while little is spent, and by the energy that softening costs otherwise."""

    def __init__(self, shell, start, driven):
        super().__init__(shell, start)
        self.driven, self.passed = driven, np.zeros(5)
        start.known.update(work=0.0, dissipated=np.zeros(5), drilling=0.0, carried=0.0, sense=1.0, gain=0.0)
        self.intact = float(shell.given @ self._slope_of_force(start)) if driven else 1.0

    def _slope_of_force(self, state):
        shell = self.shell
        shell.begin(state)
        force, _, _ = shell.linearize(state.y, state.level)
        change = 1e-6 * state.rate
        return (shell.assemble(shell.facets.evaluate(state.y + change, stiffness=False)[0]) - force) / 1e-6

    def carried(self, state):
        return float(self.shell.given @ state.force) / self.intact if self.driven else float(state.level)

    def ahead(self, a, previous):
        """The tangent with which the path leaves the state a. A family at its strength fails on where the motion raises its
        index and rests where the motion lowers it, so the tangent and the set of failing families must agree. Behind a step in which
        something failed a rising load comes first, for a slowly loaded shell takes it where it can, and a falling one only if it
        spends energy; otherwise the path goes on in its sense. Sets ``rate`` and ``weighted`` and, in ``known``,
        the sense, what the path spends per load factor and the families that fail."""
        shell, facets, known = self.shell, self.shell.facets, a.known
        limit = np.maximum(known["history"].kappa, 1.0)
        whole = ~facets.law.broken(known["history"])
        ready = (known["index"] >= limit * (1.0 - 2.0 * ONSET)) & whole
        onward = 1.0 if previous is None else np.sign(float(previous @ a.weighted)) or 1.0
        known.update(sense=float(onward), gain=0.0, failing=ready & False)
        now, best = self._index(a.y, a), None
        shell.begin(a)

        def tangent(failing):
            facets.failing = failing
            try:
                _, k, rate = shell.linearize(a.y, a.level)
                spend = shell.spending(a.y)
            finally:
                facets.failing = None
            along = shell.spread(_steps.Factor(k).solve(rate), shell.given)
            return along, float(spend @ along)

        def rise(along, sense):
            small = SMALL * shell.size / max(shell.length(along), 1e-300)
            return (self._index(a.y + sense * small * along, a) - now) / limit

        was_failing = len(self.states) > 1 and self.states[-2].known["failing"].any()
        if ready.any():
            first = tangent(ready)
            if previous is not None:                                         # the load factor's sense along the motion so far
                onward = np.sign(float(previous @ (shell.weight * first[0]))) or 1.0
            idle = tangent(ready & False)
            senses = (1.0, -1.0) if was_failing else (onward, -onward)
            # from all that are ready, and where that finds no agreement from none, adding the one that rises most
            for sense, start in [(s, start) for s in senses for start in ((ready, first), (ready & False, idle))]:
                failing, (along, gain) = start
                seen, single = set(), not failing.any()
                for _ in range(TURNS):
                    change = rise(along, sense)
                    wrong = ready & ((change > 0.0) != failing)
                    if not wrong.any():
                        if gain * sense > 0.0 or was_failing and sense > 0.0 and not failing.any():
                            a.rate, a.weighted = along, shell.weight * along
                            known.update(sense=float(sense), gain=gain, failing=failing)
                            return
                        break
                    mark = failing.tobytes()
                    if mark in seen:
                        if single:
                            break
                        single, seen = True, set()                           # changing all at once runs in a circle
                    seen.add(mark)
                    if single:
                        wrong = np.arange(wrong.size).reshape(wrong.shape) == np.where(wrong, np.abs(change), -1.0).argmax()
                    failing = failing ^ wrong
                    along, gain = tangent(failing)
                if failing.any() and gain * sense > 0.0 and best is None:
                    best = along, gain, sense, failing
            if best is not None:                                             # no set agrees exactly: the nearest one that spends
                along, gain, sense, failing = best
                a.rate, a.weighted = along, shell.weight * along
                known.update(sense=float(sense), gain=gain, failing=failing)
                return
        elif not was_failing:
            return
        # nothing fails on. Behind a break, going back would only unload the shell, so go where the next failure comes nearer
        a.rate = tangent(ready & False)[0]
        a.weighted = shell.weight * a.rate
        small = SMALL * shell.size / max(shell.length(a.rate), 1e-300)
        there = [np.where(whole, self._index(a.y + s * small * a.rate, a) / limit, 0.0).max() for s in (1.0, -1.0)]
        known["sense"] = 1.0 if there[0] >= there[1] else -1.0

    def attempts(self, a, by_energy):
        """The function that tries a step from a of a given measure: freely, then with the failing families held."""
        plain, facets, known = self._attempts(a, by_energy), self.shell.facets, a.known
        limit = np.maximum(known["history"].kappa, 1.0)

        def attempt(measure):
            try:
                return plain(measure)
            except _steps.Failed as failed:
                if facets.failing is not None or not known["failing"].any():
                    raise
                facets.failing = known["failing"]
                try:
                    c = plain(measure)
                finally:
                    facets.failing = None
                index, on = c.known["index"], known["failing"]
                if np.any(index[on] < limit[on] * (1.0 - ONSET)) or \
                        np.any((index > limit * (1.0 + ONSET)) & ~on & ~facets.law.broken(known["history"])):
                    raise failed
                return c
        return attempt

    def _attempts(self, a, by_energy):
        shell, known = self.shell, a.known
        size, sense = np.linalg.norm(a.weighted), known["sense"]
        if not by_energy:
            return lambda length: _steps.solve_state(shell, a, sense * length / size * a.rate, a.level + sense * length / size, arc=length)
        law, start = shell.facets.law, shell.facets.law.spent(known["history"])

        def attempt(amount):
            def control():
                now = law.spent(shell.facets.known["history"])
                return now - start - amount, shell.spending(control.y), 1e-7 * amount
            by = amount / known["gain"]
            # the control reads the state that was linearized last
            plain = shell.linearize

            def linearize(y, level):
                control.y = y
                return plain(y, level)
            shell.linearize = linearize
            try:
                return _steps.solve_state(shell, a, by * a.rate, a.level + by, control=control)
            finally:
                del shell.linearize
        return attempt

    def _index(self, y, a):
        """The failure indices at y, reached from the state a."""
        law = self.shell.facets.law
        return law.index(law.ply_strain(np.einsum("tqai,ti->tqa", law.strain, self.shell.facets.local(y)[2])), a.known["history"])

    def _to_event(self, attempt, a, amount, by_energy):
        """The step from a, shorter than ``amount``, that ends where the first idle family starts to fail or the first
        failing one is broken, or None. The tangent at a tells where that is, and the states found correct it."""
        known = a.known
        limit, end = np.maximum(known["history"].kappa, 1.0), self.shell.facets.law.ends(known["history"].last)
        waiting = known["failing"] | ~self.shell.facets.law.broken(known["history"])      # broken ones have no event left
        limit = np.where(known["failing"], end, limit)
        per = 1.0 / known["gain"] if by_energy else known["sense"] / np.linalg.norm(a.weighted)       # load factor per measure

        def beyond(index):
            return float(np.where(waiting, index / limit, 0.0).max()) - 1.0

        def zero(value, low, high):
            below, above = value(low), value(high)
            if below is None or above is None or below >= -ONSET or above <= 0:
                return None
            for _ in range(60):
                middle = low + (high - low) * min(max(-below / (above - below), 0.02), 0.98)
                now = value(middle)
                if abs(now) <= 0.1 * ONSET:
                    return middle
                low, below, high, above = (middle, now, high, above) if now < 0 else (low, below, middle, now)
            return middle

        try:
            guess = zero(lambda m: beyond(self._index(a.y + m * per * a.rate, a)), 0.0, amount)
        except _co.TooFar:
            return None
        if guess is None:
            return None
        start = beyond(known["index"])
        for _ in range(TRIES):
            self.shell.facets.failing = known["failing"]                     # up to there no other family fails
            try:
                state = attempt(guess)
            except _steps.Failed:
                return None
            finally:
                self.shell.facets.failing = None
            value = beyond(state.known["index"])
            if abs(value) <= ONSET:
                return state, guess
            guess *= -start / (value - start)
            if not 0.0 < guess <= amount:
                return None
        return None

    def step(self, attempt, amount, smallest, by_energy):
        """(end, measure, sure) of the longest step from the last state that converges and follows the path."""
        shell, a = self.shell, self.states[-1]
        before = self.states[-2] if len(self.states) > 1 else None
        sense, kept, reason, tried = a.known["sense"], None, "", False
        while True:
            try:
                c = attempt(amount)
                moved = shell.weight * (c.y - a.y)
                loss = float((a.known["factors"] - c.known["factors"]).max())
                spent = shell.facets.law.spent(c.known["history"]) - shell.facets.law.spent(a.known["history"])
                if loss > LOSS:
                    kept, reason = c, f"a ply lost {loss:.2g} of its stiffness in the step"
                elif a.known["gain"] and spent <= 0.0:
                    kept, reason = None, "the step turned back: it dissipates nothing where the shell was failing"
                elif self.kind(a, c) in ("bifurcation", "both"):
                    kept, reason, self.beyond = c, "", c
                    if amount * 0.5 < smallest:
                        return c, amount, True
                elif self.missing(a, c) > BALANCE:
                    kept, reason = c, "the load bent sharply in the step"
                elif _steps.along_path(self.base, a, c, moved, sense) and (by_energy or _steps.continuous(shell, before, a, c, False)):
                    return c, amount, True
                else:
                    kept, reason = c, "the step left its branch"
            except _steps.Failed as failed:
                kept, reason = None, str(failed)
            if not tried:
                tried = True
                found = self._to_event(attempt, a, amount, by_energy)
                if found is not None and _steps.along_path(self.base, a, found[0], shell.weight * (found[0].y - a.y), sense):
                    return *found, True
            if amount * 0.5 < smallest:
                break
            amount *= 0.5
        c = self.beyond
        if kept is None and c is not None and c.count != a.count and (c.level - a.level) * sense > 0:
            return c, amount, True
        if kept is None:
            raise _steps.Failed(f"{reason}, after the step was halved to {amount:.3g} of its measure")
        return kept, amount, False

    def exchange(self, a, c):
        """Work of the loads from a to c, the energy spent there by mode and that lost with the drilling stiffness, as means of the
        two ends."""
        shell = self.shell
        lost = 0.5 * (a.known["release"] + c.known["release"]) * (a.known["factors"] - c.known["factors"])
        if self.driven:
            work = 0.5 * float(shell.given @ (a.force + c.force)) * (c.level - a.level)
        else:
            work = 0.5 * (a.level + c.level) * float(shell.load @ (c.y - a.y))
        drilling = 0.5 * float((a.known["tied"] + c.known["tied"]) @ (a.known["tie"] - c.known["tie"]))
        return work, np.bincount(c.known["mode"].ravel(), lost.ravel(), 5), drilling

    def missing(self, a, c):
        """The part of a step's energy that its work, stored and spent energy disagree by."""
        work, spent, drilling = self.exchange(a, c)
        stored = c.known["energy"] - a.known["energy"]
        return abs(work - stored - spent.sum() - drilling) / max(abs(work), abs(stored), spent.sum(), 1e-300)

    def add(self, c, sure):
        """Append a state with its energies."""
        a = self.states[-1]
        work, spent, drilling = self.exchange(a, c)
        c.known.update(work=a.known["work"] + work, dissipated=a.known["dissipated"] + spent, drilling=a.known["drilling"] + drilling,
                       carried=self.carried(c))
        a.known.pop("release", None)
        super().add(c, sure)

    def _stride(self, a, attempt, amount, smallest, by_energy):
        """A step of this measure; if it finds no end or an unsure one, one of the other measure; if that fails too, one as long as
        the steps of late, since steps shortened at a corner of the path may be too short to leave it."""
        found = failed = None
        per = abs(a.known["gain"]) / np.linalg.norm(a.weighted)              # energy per length
        for turn in range(2 if per else 1):
            if turn:
                by_energy, amount = not by_energy, amount / per if by_energy else amount * per
                attempt, smallest = self.attempts(a, by_energy), amount * 0.5 ** _steps.HALVINGS
            try:
                c, taken, sure = self.step(attempt, amount, smallest, by_energy)
            except _steps.Failed as stop:
                failed = stop
                continue
            found = c, taken, sure, amount, smallest, by_energy, attempt
            if sure:
                return found
        longest = max((self.shell.length(q.y - p.y) for p, q in zip(self.states[-RECENT:], self.states[-RECENT + 1:])), default=0.0)
        attempt = self.attempts(a, False)
        for k in range(RETRIES):
            length = longest * 0.25 ** k
            try:
                c, taken, sure = self.step(attempt, length, length, False)
            except _steps.Failed:
                continue
            if sure:
                return c, taken, True, length, length, False, attempt
        if found is None:
            raise failed
        return found

    def follow(self, first, largest, stop_level, stop_at, limit):
        """Follow the path; the reason of its end."""
        shell, law = self.shell, self.shell.facets.law
        ds, (longest, strict) = first * shell.length(self.states[0].rate), largest
        if ds == 0.0:
            raise _steps.Failed("the load moves nothing")
        ds, longest = (min(ds, longest), longest) if strict else (ds, max(ds, longest))
        smallest_length, by_energy, amount, previous = ds * 0.5 ** _steps.HALVINGS, False, ds, None
        peak, climbing = 0.0, True
        while len(self.states) <= limit:
            a = self.states[-1]
            try:
                self.ahead(a, previous)
            except _co.TooFar as stop:
                raise _steps.Failed(str(stop)) from None
            if by_energy and not a.known["gain"]:
                by_energy, amount = False, max(self._last_length(), smallest_length)
            attempt = self.attempts(a, by_energy)
            smallest = amount * 0.5 ** _steps.HALVINGS if by_energy else min(smallest_length, amount)
            c, taken, sure, amount, smallest, by_energy, attempt = self._stride(a, attempt, amount, smallest, by_energy)
            landed, name = None, None
            if stop_level is not None and (a.level - stop_level) * (c.level - stop_level) <= 0 and a.level != stop_level:
                part = (stop_level - a.level) / (c.level - a.level)
                try:
                    landed, name = _steps.solve_state(shell, a, part * (c.y - a.y), stop_level), "stop_load_factor"
                except _steps.Failed:
                    if taken > smallest:
                        amount = 0.5 * taken
                        continue
            elif stop_at is not None and (a.y[stop_at[0]] - stop_at[1]) * (c.y[stop_at[0]] - stop_at[1]) <= 0 and a.y[stop_at[0]] != stop_at[1]:
                landed, name = self._land(attempt, a, c, taken, *stop_at), "stop_displacement"
            if landed is not None:
                self.add(landed, sure)
                return name
            self.add(c, sure)
            self.look_back()
            previous = shell.weight * (c.y - a.y)
            if np.any(law.broken(c.known["history"]) & (c.known["factors"] > 2.0 * RESIDUAL)):
                # a family broke at the end of the step: the shell finds its balance without the little that it carried
                c.known["failing"] = a.known["failing"]
                try:
                    c = _steps.solve_state(shell, c, np.zeros(shell.n), c.level)
                    self.add(c, True)
                except _steps.Failed:
                    pass
            carried = c.known["carried"]
            peak = max(peak, carried)
            # where one facet breaks alone the load falls and comes back; it has dropped when a crest stays low
            if carried < self.states[-2].known["carried"] and climbing:
                climbing = False
                if self.states[-2].known["carried"] < self.drop * peak and c.known["dissipated"].sum() > 0.0:
                    return "load_drop"
            elif carried > self.states[-2].known["carried"]:
                climbing = True
            if self.driven and c.level and abs(carried / c.level) < BROKEN:
                return "collapse"
            # the measure and the size of the next step
            spent = law.spent(c.known["history"]) - law.spent(a.known["history"])
            loss = float((a.known["factors"] - c.known["factors"]).max())
            grow = min(max(np.sqrt(_steps.DESIRED / max(c.iterations, 1)), 0.5), 1.0 if taken < amount else 2.0)
            if loss > 0.0:
                grow = min(grow, max(AIM * LOSS / loss, 0.25))
            now = spent > SPENDING * abs(c.known["energy"] - a.known["energy"])
            if now:
                amount = grow * spent
            else:
                amount = min(grow * (taken if not by_energy else shell.length(c.y - a.y)), longest)
            by_energy = now
        return "step_limit"

    def _last_length(self):
        return self.shell.length(self.states[-1].y - self.states[-2].y) if len(self.states) > 1 else 0.0


def _sublayers(layers, count):
    return [replace(ply, thickness=float(ply.thickness) / count) for ply in layers for _ in range(count)]


def solve_damaged_shell_path(mesh, *, layers, strengths, fracture_energies, material_axis, criterion="hashin_rotem", sublayers=1,
                             oversized_facets="refuse", shear_correction_factor=5.0 / 6.0, gauge_pressure=None, pressure_load=None,
                             traction=None, force=None, held=None, prescribed=None, held_vertices=None, first_load_factor_step=0.05,
                             largest_step=None, stop_load_factor=1.0, stop_displacement=None, end_load_ratio=0.5,
                             step_limit=1000) -> DamagedShellPath:
    """Follow a laminated shell through large deflection, buckling and the failure of its plies until it stops carrying more.

    Experimental, and an upper estimate; every result with damage says so with ``ShellDamageExperimentalWarning``.

    The shell, its loads, supports and steps as in galerkin.shell_path.solve_laminated_shell_path, without temperatures.
    ``strengths``, ``fracture_energies``, ``criterion`` and ``oversized_facets`` as in
    galerkin.laminate_crack_band.solve_crack_band_shell. ``sublayers``: equal parts into which each ply is cut, each with
    damage of its own; thick plies that bend need more than one.

    The path also ends ("load_drop") when the load carried falls below ``end_load_ratio`` of its largest value."""
    caller = "solve_damaged_shell_path"
    _sh.check_laminated(mesh, material_axis, (shear_correction_factor, gauge_pressure, traction, force, prescribed, None, None), caller)
    if gauge_pressure is not None and pressure_load != "fixed_direction":
        raise ValueError('a pressure keeps its direction here and does not follow the surface: say so with pressure_load="fixed_direction"')
    if gauge_pressure is None and pressure_load is not None:
        raise ValueError("pressure_load goes with a gauge_pressure")
    strengths, energies = _band.material_records(layers, strengths, fracture_energies, criterion)
    if oversized_facets not in ("refuse", "lower_strength"):
        raise ValueError('oversized_facets must be "refuse" or "lower_strength"')
    for name, value in (("sublayers", sublayers), ("step_limit", step_limit)):
        if isinstance(value, bool) or not isinstance(value, (int, np.integer)) or value < 1:
            raise ValueError(f"{name} must be a positive integer")
    drop = _steps.scalar("end_load_ratio", end_load_ratio)
    if not 0.0 <= drop < 1.0:
        raise ValueError("end_load_ratio must lie in [0, 1)")
    first = _steps.scalar("first_load_factor_step", first_load_factor_step, above=0.0)
    correction = _steps.scalar("shear_correction_factor", shear_correction_factor, above=0.0)
    if stop_load_factor is not None:
        stop_load_factor = _steps.scalar("stop_load_factor", stop_load_factor)
        if stop_load_factor <= 0.0:
            raise ValueError("stop_load_factor must be positive: turn the load instead")
    geo = _sh.ShellGeometry(mesh)
    stop_at = _steps.displacement_stop(stop_displacement, len(geo.nodes3))

    axis = _sh.material_rotation(geo, material_axis)
    section = _sh.layer_section(layers, correction)
    a, b, d, s, _ = _sh.facet_section(*axis, section)
    tied, _ = _sh.laminate_local_stiffness(geo, a, b, d, s)
    loose, _ = _sh.laminate_local_stiffness(geo, a, b, d, s, np.zeros(len(geo.tri)))
    names = [f.name for f in fields(PlyFractureEnergy)]
    plies = _band.Plies(layers, correction)
    length = _band.band_lengths(SimpleNamespace(axis=axis, geo=geo), plies.theta)
    energy = _band.record_table(energies, names)
    strength, lowered, size_ratio, used = _band.sized_strengths(_band.record_table(strengths, _band.STRENGTH_NAMES), energy, plies, length,
                                                                oversized_facets, criterion)
    cut = np.repeat(np.arange(len(layers)), sublayers)
    law = PlyDamage(geo, axis, _band.Plies(_sublayers(layers, sublayers), correction), strength[:, cut], energy[cut], length[:, cut],
                    criterion, tied - loose)

    load, is_held, given, fixed, owner = _steps.loads_and_holds(mesh, geo, gauge_pressure, traction, force, held, prescribed,
                                                                 held_vertices, caller)
    axes, is_held, given, supports = _steps.edge_supports(geo, fixed)
    # twice the distance of the farthest vertex from the middle: a box around the shell would change as the shell is turned
    size = 2.0 * float(np.linalg.norm(geo.nodes3 - geo.nodes3.mean(axis=0), axis=1).max())
    largest = (max(section[4], size / 200.0), False) if largest_step is None else \
        (_steps.scalar("largest_step", largest_step, above=0.0), True)
    facets = _Facets(geo, law, axes)
    facets.k = tied                                                          # for the rounding of the forces
    shell = _Shell(geo, facets, load, given, is_held, size)
    zero = np.zeros(shell.n)
    origin = _steps.state_at(zero, 0.0)
    origin.known = {"history": law.start()}
    start = _steps.solve_state(shell, origin, zero, 0.0)
    path = _Path(shell, start, bool(np.any(given)))
    path.drop = drop
    reason = None
    try:
        end = path.follow(first, largest, stop_load_factor, stop_at, int(step_limit))
    except _steps.Failed as failed:
        end = "not_converged"
        reason = f"after load factor {path.states[-1].level:.6g}: {failed}"
    reason = reason or {
        "stop_load_factor": f"load factor {stop_load_factor} was reached", "stop_displacement": "the displacement was reached",
        "load_drop": f"the load carried fell below {drop:g} of its largest value",
        "collapse": "only the residual stiffness of the plies is left",
        "step_limit": f"step_limit = {step_limit} steps were taken; the last load factor is {path.states[-1].level:.6g}"}[end]
    return _result(path, supports, owner, end, reason, sublayers, section[4], (lowered, size_ratio, used))


def _result(path, supports, owner, end, reason, sublayers, thickness, sizes):
    shell, states = path.shell, path.states
    facets, law, geo = shell.facets, shell.facets.law, shell.geo
    count = len(states)
    moved = np.array([facets.displacement(s.y) for s in states])
    force, about = _steps.support_totals(shell, states, moved, owner, supports)
    known = [s.known for s in states]
    level, carried = np.array([s.level for s in states]), np.array([k["carried"] for k in known])
    strain, relative, shear, where = np.empty(count), np.empty(count), np.empty(count), np.empty(count, dtype=int)
    for i, s in enumerate(states):
        _, _, d, _, _, relative[i] = facets.local(s.y)
        g = np.einsum("tqai,ti->tqa", law.strain, d)
        outer = np.concatenate([g[..., :3] - v * 0.5 * thickness * g[..., 3:6] for v in (-1.0, 1.0)]).reshape(-1, 3)
        strain[i] = (np.abs(0.5 * (outer[:, 0] + outer[:, 1])) + 0.5 * np.hypot(outer[:, 0] - outer[:, 1], outer[:, 2])).max()
        matrix = known[i]["factors"][..., 1]
        pull = np.einsum("tp,p,pab,tb->ta", matrix, law.plies.thickness, law.transverse, g[..., 6:].mean(axis=1))
        size = np.linalg.norm(pull, axis=1)
        where[i], shear[i] = size.argmax(), size.max()
    shape = (len(geo.tri), -1, sublayers)
    lost = [1.0 - known[i]["factors"] for i in (int(carried.argmax()), -1)]
    top = int(carried.argmax())
    passed = bool(carried[top:].min() < (1.0 - PASSED) * carried[top]) and bool(known[-1]["dissipated"].sum() > 0.0)
    hurt = [i for i, k in enumerate(known) if (k["history"].kappa > 1.0).any()]
    first = None
    if hurt:
        i = hurt[0]
        ratio = known[i]["history"].kappa
        t, p, f = (int(v) for v in np.unravel_index(np.argmax(ratio), ratio.shape))
        first = (float(level[i]), float(carried[i]), t, p // sublayers, p % sublayers, MODES[known[i]["mode"][t, p, f]])
    counts, signs = np.array([s.count for s in states]), np.array([k["sign"] for k in known])
    turned = np.cumsum(np.concatenate([[False], signs[1:] != signs[:-1]])) > 0
    critical = tuple(ShellCriticalPoint(*p) for p in path.critical())
    stable = (counts == 0) & ~turned
    _warn(path, end, reason, level, counts, stable, critical, strain, relative, bool(hurt))
    dissipated = np.array([k["dissipated"] for k in known])
    y = np.array([s.y for s in states]).reshape(count, -1, 6)
    return DamagedShellPath(
        level, carried, moved, y[:, :, 3:].copy(), geo.edges.copy(), force, about, np.array([k["work"] for k in known]),
        np.array([k["energy"] for k in known]), dissipated.sum(axis=1), dissipated, lost[1][..., FIBER].reshape(shape),
        lost[1][..., 1].reshape(shape), lost[0][..., FIBER].reshape(shape) if passed else None,
        lost[0][..., 1].reshape(shape) if passed else None, float(level[top]) if passed else None,
        float(carried[top]) if passed else None, *(first or (None,) * 6), counts, signs, stable, critical, shear, where, *sizes,
        tuple(path.unsure), path.came_back, strain, relative, end, reason)


def _warn(path, end, reason, level, counts, stable, critical, strain, relative, hurt):
    def say(text, kind=ShellPathWarning):
        warnings.warn(text, kind, stacklevel=4)

    if hurt:
        say(_EXPERIMENTAL, ShellDamageExperimentalWarning)
    if np.any(counts > 0):
        i = int(np.argmax(counts > 0))
        near = [p for p in critical if p.step + 1 == i]
        say(f"the shell can buckle away from this path from load factor {level[i]:.6g} on, without more damage ({counts[i]} negative "
            "eigenvalues): a higher load on it is not a strength" + (". Give it an imperfection (galerkin.shell_path.imperfect_mesh)"
                                                                       if near and near[0].kind != "limit" else ""))
    if path.unsure:
        say(f"at steps {', '.join(map(str, path.unsure[:5]))} the path may have changed branch, or a ply lost much of its stiffness at once")
    if path.came_back is not None:
        i, j = path.came_back
        say(f"state {i} came back to state {j} (load factor {level[j]:.6g}) after the path had left it")
    if end in ("not_converged", "step_limit"):
        say(f"the path ended early, {reason}")
    if strain.max() > STRAIN:
        say(f"the largest strain is {strain.max():.3g}; the facets assume small strain (up to about {STRAIN:g}). In a crack it has no "
            "such meaning")
    if relative.max() > RELATIVE:
        say(f"a point turned by {relative.max():.3g} rad against its facet: refine the mesh there (below {RELATIVE:g})")
