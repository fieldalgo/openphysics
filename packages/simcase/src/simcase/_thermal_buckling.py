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
#: the structure is solved at more times until no more than this can be missing of the inverse of the factor at any other
LEFT = 0.05
#: temperatures that differ by less than this part are the same
ROUNDING = 1e-9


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

    The stress is linear in the temperature. So that of a time without a solve is the sum of the solved ones with the weights that
    give its temperature, but for what is left of the temperature then; the structure is solved at the time where most is left until
    that hardly matters anywhere. The inverse of the factor is convex and grows with the load: at a time whose stress is c times that
    of a time already checked plus a rest, it is at most c times that one's plus that of the rest, which the screen bounds without a
    solve. So the time with the largest bound is checked first, and the others need no check of their own once their bound is below
    1. At most ``CHECKS`` times are checked and ``SOLVES`` more solved; where that is not enough, or a check fails,
    ``W-CHECK-FAILED`` says so for a part near buckling."""
    from galerkin.kernels import BucklingScreen, BucklingTooLarge, highest_strain, lowest_modulus, thermal_buckling
    free = float(mech["stress_free_temperature"])
    young = lowest_modulus(mesh, **_modulus(mech))
    history = _History(mesh, temperatures, stresses)
    expands = _expansion(mesh, mech)
    warmest = max(float(np.abs(np.asarray(temperature, dtype=float)[:int(mesh.num_nodes)] - free).max()) for temperature in temperatures)

    def strongest():
        return max(highest_strain(stress, young) for stress in history.solved.values())
    highest = max(strongest(), 2 * expands * warmest * (len(stresses) < len(times)))
    screen = BucklingScreen(mesh, highest, **_modulus(mech))
    if not screen.levels:
        return
    for _solve in range(SOLVES - CHECKS):
        k, left = history.farthest()
        if screen.bound(expansion=expands * left) <= LEFT:
            break
        history.add(k, stress_at(k))
    if strongest() > highest:
        screen = BucklingScreen(mesh, strongest(), **_modulus(mech))
    unknown = [screen.bound(expansion=expands * left) for left in history.left]
    bounds, checked, failed = [screen.bound(history.stress(k)) + unknown[k] for k in range(len(times))], {}, {}
    scaled = {}
    buckled = {}                                                                 # {time: what was found}, where it buckles

    def tighten(k):
        """The bound of time ``k`` from the checked ones."""
        kept = list(checked)
        base = np.stack([scaled[j] for j in kept])
        share = nnls(base @ base.T, base @ history.scaled(k))[0] if np.any(base) else np.zeros(len(kept))
        rest = history.stress(k, dict(zip(kept, share)))
        bounds[k] = min(bounds[k], float(share @ [checked[j] + unknown[j] for j in kept]) + screen.bound(rest) + unknown[k])
    while True:
        every = {k: bounds[k] for k in range(len(times)) if k not in checked and k not in failed}
        worst = max(every, key=every.get, default=None)
        enough = max((NEARER / found.factor for found in buckled.values()), default=1.0)
        if worst is None or every[worst] < enough or len(buckled) > FURTHER:
            every = {}
            break
        if len(checked) + len(failed) == CHECKS:
            break
        parts = screen.parts(history.stress(worst) if unknown[worst] <= LEFT else stress_at(worst))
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
        scaled[worst] = history.scaled(worst)
        for k in range(len(times)):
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
    near = [(parts[0], k) for k in left for parts in (screen.parts(history.stress(k)),) if parts and parts[0].factor < NEAR]
    if near:
        _times_left(doc, entry, times, [near[0][1], *(k for k in left if k != near[0][1])], len(checked), near[0][0])
    elif any(unknown[k] > LEFT for k in left):
        _times_left(doc, entry, times, [k for k in left if unknown[k] > LEFT], len(checked), None)


class _History:
    """The stresses of a history of ``temperatures`` from those at the times ``stresses``: each time's temperature as a sum of the
    solved ones with weights that add up to 1, for the loads that do not change, and ``left[k]``, the largest rest of it in K."""

    def __init__(self, mesh, temperatures, stresses):
        self.warm = np.array([np.asarray(t, dtype=float)[:int(mesh.num_nodes)] for t in temperatures])
        self.solved = {k: np.asarray(stress, dtype=float) for k, stress in stresses.items()}
        self.volume = np.sqrt(mesh.volumes())[:, None, None]
        if len(self.solved) == len(self.warm):
            self.weights, self.left = np.eye(len(self.warm)), np.zeros(len(self.warm))
        else:
            self._weigh()

    def _weigh(self):
        at = sorted(self.solved)
        first = self.warm[at[0]]
        weights = np.zeros((len(self.warm), 0))
        if len(at) > 1:
            weights = np.linalg.lstsq((self.warm[at[1:]] - first).T, (self.warm - first).T, rcond=ROUNDING)[0].T
        self.weights = np.column_stack((1 - weights.sum(axis=1), weights))
        self.weights[at] = np.eye(len(at))
        self.left = np.abs(self.warm - self.weights @ self.warm[at]).max(axis=1)

    def farthest(self):
        """The time without a solve whose temperature is farthest from the sums of the solved ones, and by how much, K."""
        k = int(np.argmax(self.left))
        return k, float(self.left[k])

    def add(self, k, stress):
        self.solved[k] = np.asarray(stress, dtype=float)
        self._weigh()

    def stress(self, k, less=None):
        """(T, 3, 3) at time ``k``; ``less``: {time: weight} of those to take away."""
        weights = self.weights[k] - sum(w * self.weights[j] for j, w in (less or {}).items())
        total = np.zeros_like(next(iter(self.solved.values())))
        for j, weight in zip(sorted(self.solved), weights):
            if weight:
                total += weight * self.solved[j]
        return total

    def scaled(self, k):
        """The stress at time ``k`` as a vector whose products with those of other times are volume integrals."""
        return (self.volume * self.stress(k)).ravel()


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
