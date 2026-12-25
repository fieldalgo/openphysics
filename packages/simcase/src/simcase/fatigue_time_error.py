# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How far the study times put a fatigue life off, and ``W-TIME-STEP`` at ``results.fatigue``.

Two errors are looked at together. A backward-Euler temperature lags behind, and a stress may peak between two study times. A life
goes with a high power of the stress, so both can change it by a large factor.

The heat is solved again with every study step cut into quarters, and with each part halved; the first quarter of a step in which
the loads change suddenly (the first one, and those after a source switches) is cut further, down to 1/64 of the step.
Each gives a history and a shortest life. The two lives, extrapolated in their logarithm, against the run's own are what the study
times do to the life. The stress is linear in the temperature rise, so the run's own stresses, combined to fit each temperature, show
which times begin or end the damaging cycles. Only there, and at the times beside them, is the elastic system solved. Extrapolating the
temperatures instead overshoots in the first steps after a sudden change. Nothing of the run changes.
"""
from __future__ import annotations

import numpy as np

from . import fatigue_life

CODE = "W-TIME-STEP"
#: a life off by more than this factor, either way, is told; every one off by 1.25 was found with it
FACTOR = 1.17
#: the ends of the parts of a study step, and of one that begins with a sudden change of the loads
PARTS = 4
QUARTERS = (0.25, 0.5, 0.75, 1.0)
SUDDEN = (1 / 64, 1 / 32, 1 / 16, 1 / 8, *QUARTERS)
#: tetrahedra whose cycles choose the times: in each region this many of the widest stress range and of the highest stress
LOOKED_AT = 64
#: how often the times to solve the stress at are chosen at most
PASSES = 4
#: the factor within which the life should be with the steps the warning names
AIM = 1.08
#: repeats above which it is no longer useful by what factor a life is off
ENDLESS = 1e18


def cut(time, sudden=()):
    """The parts of each study step, as a list of the times at which they end; ``sudden`` are the times of the load changes."""
    time = np.asarray(time, dtype=float)
    return [np.append(start + (end - start) * np.array(SUDDEN if start in sudden else QUARTERS)[:-1], end)
            for start, end in zip(time, time[1:])]


def finer_temperature(heat, ends, bound):
    """(1 + the number of all parts, N) K at the start and at the ``ends`` of the parts (``cut``), one time step for each part; the
    solver holds at most about ``bound`` values at once."""
    from galerkin.transient_heat3d import solve_transient_heat_3d

    from .thermal3d_natural import natural
    from .thermal_transient3d import natural_groups
    stored = np.asarray(heat.temperature)
    mesh = natural(heat.doc, heat.mesh, heat.built, groups=natural_groups(heat.doc.sole_physics()[1]))[0]
    rows, at, start = [stored[:1]], 0, float(heat.time[0])
    together = max(1, int(bound // (max(map(len, ends)) * stored.shape[1])))
    while at < len(ends):
        times = np.concatenate([[start], *ends[at:at + together]])
        solution = solve_transient_heat_3d(mesh, **{**heat.inputs, "time": times, "initial_temperature": rows[-1][-1]})
        rows.append(np.array(np.asarray(solution.temperature)[1:]))
        at, start = at + together, float(times[-1])
    return np.concatenate(rows)


def halved(time, ends):
    """``ends`` with every part halved."""
    starts = np.concatenate([[float(time[0])], *ends])[:-1]
    first = np.cumsum([0, *map(len, ends)])
    return [np.column_stack([(starts[a:b] + part) / 2, part]).ravel() for a, b, part in zip(first, first[1:], ends)]


def _likely_worst(regions, history, count):
    """The columns of ``history`` (Q, C) with the widest range and with the highest value, ``count`` of each in every region."""
    width, top, chosen = np.ptp(history, axis=0), history.max(axis=0), []
    for j in np.unique(regions):
        columns = np.flatnonzero(regions == j)
        chosen += [columns[np.argsort(-of[columns], kind="stable")[:count]] for of in (width, top)]
    return np.unique(np.concatenate(chosen))


def _measured(stress, measure):
    """``galerkin.fatigue.equivalent_stress``, or for the largest principal stress, whose eigenvalues take long, a bound above it."""
    from galerkin.fatigue import equivalent_stress
    if measure != "maximum_principal":
        return equivalent_stress(stress=stress, measure=measure)
    mean = np.trace(stress, axis1=-2, axis2=-1) / 3
    square = np.sum(stress * stress, axis=(-2, -1)) - 3 * mean ** 2
    return mean + np.sqrt(2 / 3 * np.maximum(square, 0.0))


def _worst_damage(doc, mesh, table, history, columns=None):
    """The ``FatigueDamage`` of the tetrahedra of each region that can have the shortest life, from the histories (Q, C) of
    ``columns`` (all by default): the count is a loop over tetrahedra, too slow for all of them."""
    regions = np.asarray(mesh.regions) if columns is None else np.asarray(mesh.regions)[columns]
    chosen = _likely_worst(regions, history, LOOKED_AT)
    for j in np.unique(regions):
        yield fatigue_life.region_damage(doc, mesh, table, j, history[:, chosen[regions[chosen] == j]])


def telling_times(doc, mesh, table, stored_rise, stress, rise):
    """The rows of the temperature rises ``rise`` (Q, N) that begin or end the cycles with 98 % of the damage of the most damaged
    tetrahedra, as a set, and those whose stress has to be solved: these and the rows beside them. The stress is read off the run's own
    ``stress`` (S, T, 3, 3) at the rises ``stored_rise`` (S, N), combined by least squares."""
    from galerkin.fatigue import equivalent_stress
    share = np.linalg.lstsq(stored_rise.T, rise.T, rcond=1e-9)[0].T                    # (Q, S)
    measure = fatigue_life.requested(doc)["equivalent_stress_measure"]
    stress = np.asarray(stress, dtype=float)
    quick = np.concatenate([_measured(np.tensordot(share, stress[:, k:k + 2000], axes=1), measure)
                            for k in range(0, stress.shape[1], 2000)], axis=1)
    columns = _likely_worst(np.asarray(mesh.regions), quick, 8 * LOOKED_AT)
    history = equivalent_stress(stress=np.tensordot(share, stress[:, columns], axes=1), measure=measure)
    found, count = set(), len(rise)
    for damage in _worst_damage(doc, mesh, table, history, columns):
        largest_sum = max((total for total in damage.miner_sum if np.isfinite(total)), default=0.0)
        for total, part, cycles in zip(damage.miner_sum, damage.cycle_damage, damage.cycles):
            if not 0 < total < np.inf or total < 0.25 * largest_sum:
                continue
            largest = np.argsort(-part)
            last = int(np.searchsorted(np.cumsum(part[largest]), 0.98 * total))
            for k in largest[:last + 1]:
                found |= {int(cycles.start_index[k]) % count, int(cycles.end_index[k]) % count}
    return found, sorted({k + beside for k in found for beside in (-1, 0, 1) if 0 <= k + beside < count})


def shortest_life(doc, mesh, table, temperature, solve, stress_free_temperature, known):
    """The shortest life of the temperatures (Q, N), inf without damage, and the rows its cycles begin and end at. ``known`` is
    [rises, stresses] solved so far, and grows."""
    from galerkin.fatigue import equivalent_stress
    rise, solved, found = temperature - stress_free_temperature, {}, set()
    for _pass in range(PASSES):                                # the stresses solved so far make the next choice of times better
        found, rows = telling_times(doc, mesh, table, *known, rise)
        new = [k for k in rows if k not in solved]
        if not new:
            break
        solved.update({k: solve(temperature[k]) for k in new})
        known[0] = np.concatenate([known[0], rise[new]])
        known[1] = np.concatenate([known[1], [solved[k] for k in new]])
    if len(solved) < 2:
        return np.inf, found
    history = equivalent_stress(stress=np.stack([solved[k] for k in sorted(solved)]),
                                measure=fatigue_life.requested(doc)["equivalent_stress_measure"])
    return min(float(np.min(damage.repeats_to_failure)) for damage in _worst_damage(doc, mesh, table, history)), found


def add_note(doc, mesh, table, heat, stress, solve, life, stress_free_temperature):
    """Append the warning to ``doc`` when the study times put the shortest life off by more than ``FACTOR``. ``heat`` is the
    result of the heat stage, ``solve(temperature)`` gives the stress (T, 3, 3) at one time, ``life`` is the run's ``FatigueLife``."""
    from physmat.units import Diagnostic

    from .diagnostics import SOLVE_FAILED, DocumentError
    from .thermal_transient3d import MAXIMUM_TIMES, MAXIMUM_VALUES
    shortest = float(np.min(life.repeats_to_failure))
    if not shortest > 0:                                                        # a static failure, told elsewhere
        return
    try:
        window = heat.doc.si["physics"][heat.doc.sole_physics()[0]].get("heat_source_window")
        ends = cut(heat.time, {float(heat.time[0]), *(float(v) for v in window or ())})
        known = [np.asarray(heat.temperature) - stress_free_temperature, np.asarray(stress, dtype=float)]
        (quarters, _found), (true, found) = (shortest_life(doc, mesh, table, finer_temperature(heat, parts, MAXIMUM_VALUES), solve,
                                        stress_free_temperature, known) for parts in (ends, halved(heat.time, ends)))
    except (*SOLVE_FAILED, DocumentError) as exc:
        doc.diagnostics.append(Diagnostic(CODE, fatigue_life.WHERE, (
            f"how far the study times put the life off could not be estimated, because a solve with shorter steps failed: {exc}. "
            "Halve every step and compare the life")))
        return
    if not true < np.inf:
        return
    if 0 < quarters < np.inf and true > 0:
        true *= true / quarters
    ratio = shortest / true if true > 0 else np.inf
    if not (ratio > FACTOR or ratio < 1 / FACTOR):
        return
    again = f"solves with every step cut into {PARTS} and more put it near {true:.2g} repeats. "
    if ratio == np.inf:
        text = f"the run finds no damage, only because the study times are far apart: {again}" if shortest == np.inf else (
            f"the shortest life, {shortest:.3g} repeats, is far too long because the study times are far apart: {again}")
    else:
        text = (f"the shortest life, {shortest:.3g} repeats, is about {max(ratio, 1 / ratio):.2g} times too "
                f"{'long' if ratio > 1 else 'short'} because the study times are far apart: {again}")
    # where in its study step the earliest of the telling times lies
    fine = halved(heat.time, ends)
    place = np.concatenate([[1.0], *((part - start) / (part[-1] - start) for start, part in zip(heat.time, fine))])
    earliest = float(min(place[k] for k in found))
    step = np.concatenate([[0], *(np.full(len(part), n) for n, part in enumerate(fine))])
    first = list(dict.fromkeys(int(step[k]) for k in sorted(found, key=lambda k: place[k])))[:3]
    left = abs(float(np.log(quarters / true))) if 0 < quarters < np.inf and true > 0 else np.inf
    if np.isfinite(left):
        parts = max(PARTS * max(1, int(np.ceil(left / np.log(AIM)))), int(np.ceil(1 / earliest)))
        text += f"Cut every step of study.time into {parts}"
        times = parts * (len(heat.time) - 1) + 1
        if times > MAXIMUM_TIMES:
            text += (" where the temperature changes fast, first from " + " and from ".join(
                f"{heat.time[n]:.4g} to {heat.time[n + 1]:.4g} s" for n in first)
                     + f"; everywhere it would be {times} times, and a document takes {MAXIMUM_TIMES}")
    else:
        text += "Halve every step and compare the life"
    if min(shortest, true) > ENDLESS:
        text += f". Both lives are above {ENDLESS:.0e} repeats, too long for the factor to matter"
    doc.diagnostics.append(Diagnostic(CODE, fatigue_life.WHERE, text))
