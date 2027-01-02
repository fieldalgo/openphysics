# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-THERMAL-BUCKLING``: a thin part of a ``mechanics.thermoelastic3d`` run buckles before it reaches its temperature, which the
linear solve does not show (internal). See docs/packages/simcase/mechanics_thermoelastic3d.md, Limitations."""
from __future__ import annotations

import numpy as np
from scipy.optimize import nnls

from ._small_strain import add
from .diagnostics import SOLVE_FAILED, report_late

CODE = "W-THERMAL-BUCKLING"
#: a check that could not finish is told of where a clamped strip of the part's sizes buckles below this many times the load: an
#: estimate from the thickness, length and compression of the part, without a solve
NEAR = 2.0
#: in a history, at most this many times are checked for buckling, and at most this many more solved for their stress
CHECKS, SOLVES = 6, 50
#: so many checks that fail end the search
FAILURES = 2
#: once a time is found at which the part buckles, a time that may be this much nearer to it is looked at too, and so many at most
NEARER, FURTHER = 1.05, 2


def note(doc, mesh, stress, mech_kwargs, temperature) -> None:
    """Append the warning when the solid ``mesh`` (``Mesh3D``) of a run buckles before its ``temperature``. ``stress``: (T, 3, 3) Pa
    of its tetrahedra, as the run found it; ``mech_kwargs``: the run's keyword arguments of galerkin's solve; ``temperature``: K, its
    first values those of the vertices. A solid without a thin part under compression takes no solve, and a solve that fails leaves
    the run as it is."""
    from galerkin.kernels import BucklingTooLarge, thermal_buckling, thin_parts
    entry = f"physics.{next(iter(doc.si['physics']))}"
    temperature = np.asarray(temperature, dtype=float)[:int(mesh.num_nodes)]
    parts = thin_parts(mesh, stress=stress, **_modulus(mech_kwargs))
    if not parts:
        return
    force = sum((load.force for load in (mech_kwargs.get("traction") or {}).values()), np.zeros(3))
    thin = parts[0]
    try:
        found = thermal_buckling(mesh, parts, temperature=temperature, force=np.atleast_2d(force) if np.any(force) else None,
                                 **_given(mesh, mech_kwargs))
    except SOLVE_FAILED as exc:
        if thin.factor < NEAR:
            _not_checked(doc, entry, thin, exc, isinstance(exc, BucklingTooLarge) and not exc.coarse)
        return
    if found.factor < 1:
        _tell(doc, entry, found, temperature, mech_kwargs, bool(np.any(force)))


def _modulus(mech) -> dict:
    return {key: mech[key] for key in ("youngs_modulus", "elasticity_tensor") if key in mech}


def _given(mesh, mech) -> dict:
    """What ``thermal_buckling`` takes of the run's keyword arguments."""
    return {**{key: mech[key] for key in ("youngs_modulus", "poisson_ratio", "elasticity_tensor", "stress_free_temperature",
                                          "linear_expansion_coefficient") if key in mech},
            "prescribed_displacement": {pair: value for pair, value in mech["prescribed_displacement"].items()
                                        if pair[0] < int(mesh.num_nodes)}}


def _tell(doc, entry, found, temperature, mech_kwargs, forced, when="") -> None:
    """The warning of ``found``, a factor below 1 at ``temperature``; ``when``: " at t = 3 s" in a history."""
    change = temperature - mech_kwargs["stress_free_temperature"]
    largest = float(change[np.argmax(np.abs(change))])
    place = "({:.4g}, {:.4g}, {:.4g}) mm".format(*(1e3 * found.where))
    side = "above" if largest > 0 else "below"
    if found.loads_alone:
        what = f"the force of the fluid alone buckles this body, most near {place}, without any change of temperature"
    else:
        what = (f"{when[1:] + ' ' if when else ''}this body buckles before it reaches its temperature: it starts to bend out, most near {place}, when its largest "
                f"temperature change is {'at most ' * found.at_most}about {found.factor * abs(largest):.3g} K {side} "
                f"stress_free_temperature, and here it is {abs(largest):.3g} K" + ", with the force of the fluid as it is" * forced
                + " (the mesh is too coarse for a closer number)" * found.at_most)
    add(doc, CODE, entry, f"{what}. The linear solve does not follow that: the real deflection is far larger than the one given, and "
        "the stresses differ. Let an end of the part slide along it (a roller support, a slot or a bend), make the part thicker or "
        "shorter (the limit grows with (thickness / length)^2), or keep " +
        ("the pressure lower" if found.loads_alone else "the temperature change smaller") +
        ". mechanics.buckling3d gives the shape it buckles into, and "
        "mechanics.shell_large_displacement3d follows a thin plate beyond it when it is modelled as a shell")


def note_history(doc, mesh, entry, times, temperatures, stresses, mech, stress_at=None) -> None:
    """``note`` for a history: ``temperatures[k]``, K at the vertices, of every time ``times[k]``, and ``stresses``, {k: (T, 3, 3) Pa}
    of those at which the structure was solved. ``stress_at(k)`` solves it at another.

    The inverse of the factor is, for the stresses of a linear solid, convex and grows with the load: at a time whose stress is c
    times that of a time already checked plus a rest, it is at most c times that one's plus that of the rest, which the screen bounds
    without a solve. At a time without a stress it is at most what lies on the straight line between its neighbours, plus the screen's
    bound for the temperature's departure from that line. So the time with the largest bound is checked first, and the others need no
    solve of their own once their bound is below 1. At most ``CHECKS`` times are checked; where that is not enough, or a check fails,
    ``W-CHECK-FAILED`` says so for a part near buckling."""
    from galerkin.kernels import BucklingScreen, BucklingTooLarge, highest_strain, lowest_modulus, thermal_buckling
    free = float(mech["stress_free_temperature"])
    young = lowest_modulus(mesh, **_modulus(mech))
    at = sorted(stresses)
    rests = {k: _rest(mesh, temperatures, times, at, k, free) for k in range(len(times)) if k not in stresses}
    expands = _expansion(mesh, mech)
    highest = max(max(highest_strain(np.asarray(stresses[k], dtype=float), young) for k in at),
                  max((expands * max(rest, whole) for rest, whole, _ in rests.values()), default=0.0))
    screen = BucklingScreen(mesh, highest, **_modulus(mech))
    if not screen.levels:
        return
    stresses = {k: np.asarray(stress, dtype=float) for k, stress in stresses.items()}
    volume = np.sqrt(mesh.volumes())
    flat = {k: (volume[:, None, None] * stress).ravel() for k, stress in stresses.items()}
    bounds, checked, failed, solved = {k: screen.bound(stresses[k]) for k in at}, {}, {}, 0
    buckled = {}                                                                 # {time: what was found}, where it buckles

    def between(k):
        rest, whole, (a, b, w) = rests[k]
        return min((1 - w) * bounds[a] + w * bounds[b] + screen.bound(strain=expands * rest), screen.bound(strain=expands * whole))

    def tighten(k):
        """The bound of time ``k`` from the checked ones."""
        kept = list(checked)
        base = np.stack([flat[j] for j in kept])
        share = nnls(base @ base.T, base @ flat[k])[0] if np.any(base) else np.zeros(len(kept))
        rest = stresses[k] - sum(c * stresses[j] for c, j in zip(share, kept))
        bounds[k] = min(bounds[k], float(share @ [checked[j] for j in kept]) + screen.bound(rest))
    while True:
        known = {k: bounds[k] for k in stresses if k not in checked and k not in failed}
        every = {**known, **{k: between(k) for k in rests if k not in stresses}}
        worst = max(every, key=every.get, default=None)
        enough = max((NEARER / found.factor for found in buckled.values()), default=1.0)
        if worst is None or every[worst] < enough or len(buckled) > FURTHER:
            every = {}
            break
        if max(known.values(), default=0.0) >= 1 and not checked:                # what the first check says of one time bounds all
            worst = max(known, key=known.get)
        if worst not in stresses:                                                # the structure first: most often this settles it
            if solved == SOLVES:
                break
            solved += 1
            stresses[worst] = np.asarray(stress_at(worst), dtype=float)
            flat[worst] = (volume[:, None, None] * stresses[worst]).ravel()
            bounds[worst] = screen.bound(stresses[worst])
            at = sorted(stresses)
            rests = {k: _rest(mesh, temperatures, times, at, k, free) for k in range(len(times)) if k not in stresses}
            if checked:
                tighten(worst)
            continue
        if len(checked) + len(failed) == CHECKS:
            break
        parts = screen.parts(stresses[worst])
        try:
            found = thermal_buckling(mesh, parts, temperature=np.asarray(temperatures[worst], dtype=float), **_given(mesh, mech))
        except SOLVE_FAILED as exc:
            failed[worst] = parts, exc
            if len(failed) == FAILURES or isinstance(exc, BucklingTooLarge) and not exc.coarse:      # the same mesh at every time
                break
            continue                                                             # another time may still show that it buckles
        if found.factor < 1:
            buckled[worst] = found
        checked[worst] = bounds[worst] = 1 / (found.factor if found.factor < 1 else max(found.least, 1.0))
        for k in stresses:
            if k not in checked:
                tighten(k)
    if buckled:
        k = min(buckled, key=lambda k: buckled[k].factor)
        _tell(doc, entry, buckled[k], np.asarray(temperatures[k], dtype=float), mech, False, f" at t = {times[k]:g} s")
        return
    for k, (parts, exc) in failed.items():                                       # the likeliest first, as they were taken
        if parts and parts[0].factor < NEAR:
            _not_checked(doc, entry, parts[0], exc, isinstance(exc, BucklingTooLarge) and not exc.coarse, f" at t = {times[k]:g} s")
            return
    left = sorted((k for k in every if every[k] >= 1), key=every.get, reverse=True)
    near = [(parts[0], k) for k in left if k in stresses for parts in (screen.parts(stresses[k]),) if parts and parts[0].factor < NEAR]
    if near:
        _times_left(doc, entry, times, [near[0][1], *(k for k in left if k != near[0][1])], len(checked), near[0][0])
    elif any(k not in stresses for k in left):
        _times_left(doc, entry, times, [k for k in left if k not in stresses], len(checked), None)


def _rest(mesh, temperatures, times, at, k, free):
    """``(rest, whole, (a, b, w))`` of a time ``k`` between the solved ``a`` and ``b``: the largest difference, K, of its temperature from
    the straight line between them and from the stress-free one, and the weight of ``b``."""
    i = int(np.searchsorted(at, k))
    a, b = at[max(i - 1, 0)], at[min(i, len(at) - 1)]
    w = 0.0 if a == b else (times[k] - times[a]) / (times[b] - times[a])
    here = np.asarray(temperatures[k], dtype=float)[:int(mesh.num_nodes)]
    line = (1 - w) * np.asarray(temperatures[a], dtype=float) + w * np.asarray(temperatures[b], dtype=float)
    return float(np.abs(here - line).max()), float(np.abs(here - free).max()), (a, b, w)


def _expansion(mesh, mech) -> float:
    """At least the compressive stress, over Young's modulus, that one kelvin makes in a solid held on all sides."""
    from galerkin.kernels import lowest_modulus
    largest = 0.0
    young = lowest_modulus(mesh, **_modulus(mech))
    for index, name in enumerate(mesh.region_names):
        here = np.asarray(mesh.regions) == index
        if not here.any():
            continue
        alpha = np.asarray(mech["linear_expansion_coefficient"][name], dtype=float)
        if "elasticity_tensor" in mech:
            stress = np.abs(np.asarray(mech["elasticity_tensor"][name], dtype=float) @ (alpha if alpha.ndim else [alpha] * 3 + [0.0] * 3)).max()
        else:
            stress = abs(mech["youngs_modulus"][name] * alpha / (1 - 2 * mech["poisson_ratio"][name]))
        largest = max(largest, float(stress))
    return largest / float(young.min())


def _not_checked(doc, entry, thin, exc, large, when="") -> None:
    from physmat.units import Diagnostic
    words = " ".join(str(exc).split())
    shape = (f"by an estimate from its cross section it buckles at about {thin.factor:.2g} times this temperature change with clamped ends"
             if thin.profile else
             f"a flat strip of these sizes with clamped ends buckles at about {thin.factor:.2g} times this temperature change; a frame or "
             "another shape with such a wall can hold far more")
    report_late(doc, Diagnostic("W-CHECK-FAILED", entry, (
        f"Whether this body buckles from its temperature{when} was not checked ({words or type(exc).__name__}). A part about "
        f"{1e3 * thin.thickness:.3g} mm thick and {1e3 * thin.length:.3g} mm long is under compression, and {shape}. The result stands, "
        f"but it does not show buckling; run once more with a {'larger' if large else 'smaller'} mesh.element_size: elements of at most a "
        "twentieth of the part's length and 20 times its thickness are enough for this check")))


def _times_left(doc, entry, times, left, checked, thin) -> None:
    """``W-CHECK-FAILED`` for the times ``left`` of a history, the worst first, that the checks did not reach."""
    from physmat.units import Diagnostic
    part = "" if thin is None else (f". A part about {1e3 * thin.thickness:.3g} mm thick and {1e3 * thin.length:.3g} mm long is under "
                                    f"compression then, and would by its shape alone buckle at about {thin.factor:.2g} times this temperature change")
    report_late(doc, Diagnostic("W-CHECK-FAILED", entry, (
        f"Whether this body buckles from its temperature was checked at {checked} time(s) and not at {len(left)} more where it may, the "
        f"likeliest at t = {times[left[0]]:g} s{part}. The result stands, but it does not show buckling; run a steady "
        "mechanics.thermoelastic3d document at the temperatures of that time")))
