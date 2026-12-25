# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Checks a frame run makes on its own answer (package-private; ``simcase.mechanics_frame`` calls ``after_solve``).

``W-FRAME-SUBDIVISION``: a frequency or load factor that falls by more than ``CHANGE`` when every beam is split in
two again. ``W-SMALL-STRAIN`` (``simcase._small_strain``, whose test of the rotation this stands in for): a linear static answer that equilibrium on the deformed frame changes by
more than ``DISPLACEMENT``, or that has no stable equilibrium there. Neither changes the reported answer; each
costs further solves only where a cheap estimate does not already rule it out."""
from __future__ import annotations

import math

import numpy as np

from .diagnostics import SOLVE_FAILED, not_checked

SUBDIVISION = "W-FRAME-SUBDIVISION"
#: relative error of one member's closed-form estimate below which no second solve is made
ESTIMATE = 0.005
#: relative fall of a value on members split in two that is reported, and the fall that ends the search for a count
CHANGE, SETTLED = 0.02, 0.01
#: the largest factor on the parts, and the most galerkin members, that the checks solve with
MOST_TIMES, MOST_MEMBERS = 64, 20_000
#: relative change of the largest displacement or of the force that moves a support that is reported, the linear error of
#: one member's own deflection that is, and the parts of a member the check solves with
DISPLACEMENT, MEMBER, PARTS = 0.025, 0.05, 8
#: the change of a displacement in any direction, as a fraction of the largest, that is reported (chosen after a review):
#: a cantilever that an end moment turns by 0.3 rad draws its end in by that much of its deflection
VECTOR = 0.1
#: what the largest bending moment of a member lacks, as a fraction of the right one, that is reported when the stress it
#: lacks is also more than the second as a fraction of the member's largest normal stress (both set before measuring)
MOMENT, STRESS = 0.10, 0.05
#: torsion energy fraction above which a buckling shape is pure twist (its factor does not depend on the split)
PURE_TWIST = 1.0 - 1e-6


def after_solve(doc, model, solved, function, inputs):
    """Add the warnings of a finished frame run to ``doc``."""
    static = function == "solve_frame_3d"
    try:
        if static:
            _large_displacement(doc, model, solved)
        else:
            _subdivision(doc, model, solved, function, inputs)
    except SOLVE_FAILED as exc:
        not_checked(doc, f"physics.{next(iter(doc.si['physics']))}", (
            "whether the frame moves too far for a linear answer" if static else "the error of the parts per member"), exc)


def _finer(doc, parts):
    """``(model, inputs)`` of the document with ``parts(count)`` parts in each beam, or None above MOST_MEMBERS."""
    from . import mechanics_frame as mf
    block = doc.si["geometry"]["frame"]
    total = sum(parts(mf._counts(block, name, rec)) for name, rec in block["members"].items())
    if total > MOST_MEMBERS:
        return None
    model = mf.build_model(doc, parts)
    return model, mf.solver_inputs(doc, model)[1]


def _note(doc, code, path, message):
    from .mechanics_laminate import note
    note(doc, code, path, message)


# ----------------------------------------------------------------------------- subdivision

def _estimate(model, solved, function):
    """The largest relative error a member's own closed form gives the highest requested value: a wave of number k on
    parts of length h is too stiff by (k h)⁴/720 in the load factor and half of it in the frequency; stretching and
    twist, which have linear functions, by (k h)²/24 in the frequency."""
    x, seen, worst = model.nodes, set(), 0.0
    modes = function == "solve_frame_modes_3d"
    top = float(np.max(solved.frequency)) * 2.0 * math.pi if modes else float(np.max(solved.load_factor))
    force = None if modes else np.abs(solved.prestress.normal_force).max(1)
    for i, member in enumerate(model.members):
        if member.kind != "beam":
            continue
        h = float(np.linalg.norm(x[member.end] - x[member.start]))
        key = (id(member.section), member.youngs_modulus, member.shear_modulus, member.mass_density, round(h, 12),
               0.0 if modes else float(force[i]))
        if key in seen:
            continue
        seen.add(key)
        section, e, g = member.section, member.youngs_modulus, member.shear_modulus
        area, second = section.cross_section_area, section.second_moment_of_area
        if modes:
            rho = member.mass_density
            wave = (top * h) ** 2 * rho
            worst = max(worst, top ** 2 * rho * area * h ** 4 / (e * min(second)) / 1440.0, wave / e / 24.0,
                        wave * sum(second) / (g * section.torsion_constant) / 24.0)
        else:
            n = top * float(force[i])
            left = 1.0 - n / (min(section.shear_correction_factor) * g * area)       # shear shortens the wave
            square = n * h * h / (e * min(second)) / left if left > 0.0 else math.inf
            worst = max(worst, square ** 2 / 720.0)
    return worst


def _values(function, model, inputs):
    from .mechanics_frame import _engine
    solved = _engine(function)(model.nodes, model.members, **inputs)
    return np.asarray(solved.frequency if function == "solve_frame_modes_3d" else solved.load_factor)


def _fall(coarse, fine):
    n = min(len(coarse), len(fine))
    return coarse[:n] / fine[:n] - 1.0


def _subdivision(doc, model, solved, function, inputs):
    if _estimate(model, solved, function) < ESTIMATE:
        return
    changes, word = dict(inputs), "mode"
    if function == "solve_frame_modes_3d":
        first = np.asarray(solved.frequency)
        index = np.arange(len(first))
    else:
        # pure twist repeats one factor once per free node, so the count of such shapes grows with the split
        word = "load factor"
        first = np.asarray(solved.load_factor)
        index = np.flatnonzero(np.asarray(solved.torsion_energy_fraction) < PURE_TWIST)
        if not len(index):
            return
        if len(index) < len(first):
            changes.update(torsional_buckling=False, mode_count=len(index))
            first = _values(function, model, changes)

    def at(times):
        finer = _finer(doc, lambda count: count * times)
        return None if finer is None else _values(function, finer[0], {**finer[1], **{
            key: changes[key] for key in ("mode_count", "torsional_buckling") if key in changes}})

    second = at(2)
    if second is None:
        _note(doc, SUBDIVISION, "geometry.frame.subdivision_count",
              f"the members are long for the highest {word} asked for, and the frame is too large to be solved again "
              f"with more parts (at most {MOST_MEMBERS} galerkin members); check the values with a larger "
              "subdivision_count")
        return
    fall = _fall(first, second)
    high = np.flatnonzero(fall > CHANGE)
    if not len(high):
        return
    times, last = 2, second
    while times:
        finer = at(2 * times) if 2 * times <= MOST_TIMES else None
        if finer is None:
            times = 0
        elif _fall(last, finer).max() < SETTLED:
            break
        else:
            times, last = 2 * times, finer
    numbers = ", ".join(str(int(index[i]) + 1) for i in high)
    worst = int(high[np.argmax(fall[high])])
    _note(doc, SUBDIVISION, "geometry.frame.subdivision_count",
          f"{word}{'s' if len(high) > 1 else ''} {numbers} {'are' if len(high) > 1 else 'is'} too high: with every "
          f"member split in two again {word} {int(index[worst]) + 1} falls by "
          f"{100.0 * (1.0 - second[worst] / first[worst]):.3g} %; {_advice(doc, times)}")


def _advice(doc, times):
    from . import mechanics_frame as mf
    if not times:
        return "use many more parts per member (subdivision_count), or ask for fewer modes"
    block = doc.si["geometry"]["frame"]
    counts = {mf._counts(block, name, rec) for name, rec in block["members"].items() if rec.get("kind") != "truss"}
    if len(counts) == 1:
        return f"use subdivision_count {counts.pop() * times}"
    return f"use {times} times the subdivision_count of every member"


# ----------------------------------------------------------------------------- large displacement

def _large_displacement(doc, model, solved):
    from galerkin.kernels import frame_moments_lack, linear_frame_is_enough, second_order_frame
    enough = linear_frame_is_enough(solved, model.element_member)
    if enough == "all":
        return
    if enough:
        lacks = frame_moments_lack(solved, model.element_member, stable=True)
        if lacks is not None:
            _moments(doc, model, lacks)
            return
    finer = _finer(doc, lambda count: count * math.ceil(PARTS / count)) or _finer(doc, lambda count: count)
    if finer is None:
        if enough:                             # only the moments of a frame that long and that large are not looked at
            return
        _large(doc, "the displacements or axial forces are large enough for equilibrium on the "
              f"deformed frame to matter, and the frame is too large for the check (at most {MOST_MEMBERS} galerkin "
              "members); this linear answer may be off")
        return
    model, inputs = finer
    from .mechanics_frame import _engine
    split = _engine("solve_frame_3d")(model.nodes, model.members, **{**inputs, "stations": 5})
    if enough:
        _moments(doc, model, frame_moments_lack(split, model.element_member))
        return
    found = second_order_frame(split, model.element_member)
    text = None
    if not found["converged"]:
        text = "no equilibrium of the deformed frame was found near this answer"
        if not found["below"]:
            text = f"the loads are above the frame's buckling load, and {text}"
    elif not found["stable"]:
        text = "the frame is not stable under these loads: they are above its buckling load"
    else:
        member = int(np.argmax(np.abs(found["members"])))
        name = model.member_names[member]
        deflection = (f"the bow of member {name} from the line between its ends" if found["bows"][member]
                      else f"the deflection of member {name}")
        frame = [(found["change"], "the largest displacement"),
                 (found["reaction"], "the force or moment that moves a support")]
        change, what = max(frame, key=lambda item: abs(item[0]))
        if abs(change) <= DISPLACEMENT:
            change, what = found["members"][member], deflection
        if abs(change) > DISPLACEMENT if what != deflection else abs(_error(change)) > MEMBER:
            text = f"{what} {_off(change)}: equilibrium on the deformed frame changes it"
        elif found["vector"] > VECTOR:
            text = (f"displacements are off by up to about {100.0 * found['vector']:.2g} % of the largest one: a member that "
                    "bends or turns draws its ends in, and that movement comes out as zero in a linear answer")
        if text and found["near"]:
            text = (f"the loads are above the frame's linear buckling load, and {text}" if not found["below"] else
                    f"the loads are more than 0.9 of the frame's linear buckling load, and {text}")
    if text:
        _large(doc, text)
    else:
        _moments(doc, model, frame_moments_lack(split, model.element_member))


def _moments(doc, model, lacks):
    """The members whose bending moment lacks more than ``MOMENT`` and, with that, ``STRESS`` of their normal stress."""
    if lacks is None:
        return
    short, share = lacks
    found = np.flatnonzero((short > MOMENT) & (share > STRESS))
    if len(found):
        worst = int(found[np.argmax(short[found])])
        more = f" (and those of {len(found) - 1} more members by more than {100.0 * MOMENT:.0f} %)" if len(found) > 1 else ""
        _large(doc, f"the largest bending moment of member {model.member_names[worst]} is about {100.0 * short[worst]:.2g} % "
                    f"too small{more}: its axial force times its deflection adds to it")


def _large(doc, text):
    from ._small_strain import CODE, add
    add(doc, CODE, f"physics.{next(iter(doc.si['physics']))}",
        f"{text}; mechanics.frame3d is linear (small displacements)")


def _error(change):
    """The relative error of a linear value whose second-order one is 1 + ``change`` times it."""
    return -change / (1.0 + change) if change > -1.0 else -math.inf


def _off(change):
    """A linear value whose second-order one is 1 + ``change`` times it, in words."""
    if change <= -1.0:
        return "has the wrong sign"
    off = _error(change)
    return f"is about {100.0 * abs(off):.2g} % too {'large' if off > 0 else 'small'}"
