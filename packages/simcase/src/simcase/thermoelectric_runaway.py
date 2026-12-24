# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-THERMAL-RUNAWAY`` of the steady thermoelectric documents: a current or voltage beyond the last steady state, answered only
because the elements are coarse.

As in ``joule_runaway``, the steady states end where the heat of the current outgrows the conduction, and linear elements, which lose
the rise between their nodes, put that end too high. The engine has no quadratic elements to ask, so the distance x* - x = T'/(2 T'')
to the end on this mesh, x the logarithm of all currents and voltages, is compared with the share of the rise that an element can hide.
T' and T'' come from the engine's own residual and tangent at the answer."""
from __future__ import annotations

from collections.abc import Mapping

import numpy as np

from .edge_curvature import edge_bends, natural_faces

CODE = "W-THERMAL-RUNAWAY"
#: the warning is given where the end is nearer than this many times the hidden share of the rise, plus ``NEAR``
HIDDEN, NEAR = 0.95, 0.003
#: the relative change of a property over the rise below which no end is looked for
FEEDBACK = 0.5
#: how alike T' and T'' must be: at the end of a branch both are the mode that runs away
ALIKE = 0.8


def feedback(mesh, laws, temperature, lowest, highest):
    """The largest relative change of a property over the rise ``lowest`` to ``highest``, K."""
    tets, most = np.asarray(mesh.tets), 0.0
    for law in laws:
        for name, one in law.items() if isinstance(law, Mapping) else ((None, law),):
            if not hasattr(one, "evaluate"):
                continue
            here = tets if name is None else tets[np.asarray(mesh.regions) == list(mesh.region_names).index(name)]
            if not len(here):
                continue
            low, high = one.temperature_range
            t = np.linspace(max(low, float(temperature[here].min())), min(high, highest), 9)
            step = np.minimum(1e-3 * t, 0.25 * (high - low))
            above, below = np.minimum(t + step, high), np.maximum(t - step, low)
            a, b = (np.asarray(one.evaluate(v), dtype=float) for v in (above, below))
            size = np.maximum(np.maximum(np.abs(a), np.abs(b)), 1e-300)
            most = max(most, float(np.max(np.abs(a - b) / (above - below) / size)))
    return most * (highest - lowest)


def distance(arguments, mesh, potential, temperature):
    """``(x* - x, how alike T' and T'' are)`` at a converged state; inf where the branch does not turn or the given currents
    and voltages do not move a temperature, None where no temperature is free."""
    from galerkin.thermoelectric3d import ThermoelectricConvergenceError, ThermoelectricProblem3D
    given = {"external_resistor": None, "inward_heat_flux": None, "convection": None, "electrical_contact_conductance": None,
             "thermal_contact_conductance": None, "temperature_tolerance": None, "iteration_limit": 50,
             "prescribed_electric_potential": None, "inward_current": None, **arguments}
    problem = ThermoelectricProblem3D(mesh, **{**given, "initial_temperature": temperature,
                                               "temperature_tolerance": 1e-6 * float(np.max(temperature))})
    if len(problem.held) == problem.n:                        # every temperature is given: the mesh knows no rise
        return None, 0.0
    volts = {tag: float(v) for tag, v in (given["prescribed_electric_potential"] or {}).items()}
    amperes = {tag: float(v) for tag, v in (given["inward_current"] or {}).items()}

    def driven(x):
        problem.drive({k: v * np.exp(x) for k, v in volts.items()}, {k: v * np.exp(x) for k, v in amperes.items()})

    def residual(v, t):
        return problem.evaluate(problem.held_potential(v), t)
    driven(0.0)
    try:
        potential, temperature, *_rest = problem.newton(problem.held_potential(potential - problem.offset), problem.start)
    except ThermoelectricConvergenceError:                    # the answer was within the document's tolerance only
        return 0.0, 1.0
    middle = problem.evaluate(potential, temperature)
    solver, weight = problem._factorize(potential, middle, None)

    def solved(right):
        out = problem.reduce @ (weight * solver(weight * right))
        return out[: problem.n], out[problem.n:]
    e = 1e-4
    ends = []
    for sign in (1, -1):
        driven(sign * e)
        ends.append(problem.evaluate(problem.held_potential(potential), temperature)[3])
    dv, dt = solved(-(ends[0] - ends[1]) / (2 * e))
    if not np.any(dt):
        return np.inf, 0.0
    e = min(0.02, 0.01 * float(np.ptp(temperature) or 1.0) / float(np.max(np.abs(dt))))
    for i, sign in enumerate((1, -1)):
        driven(sign * e)
        ends[i] = problem.evaluate(problem.held_potential(potential + sign * e * dv), temperature + sign * e * dt)[3]
    driven(0.0)
    _dv2, more = solved(-(ends[0] - 2 * middle[3] + ends[1]) / e ** 2)
    alike = float(dt @ more) / float(np.linalg.norm(dt) * np.linalg.norm(more) or 1.0)
    at = int(np.argmax(np.abs(dt)))
    return (float(dt[at] / (2 * more[at])) if dt[at] * more[at] > 0 else np.inf), alike


def look(arguments, mesh, solution, prescribed):
    """``(distance, hidden share, alike, hidden K)`` or None where no end is near; ``prescribed`` the faces of given temperature."""
    temperature = np.asarray(solution.temperature, dtype=float)
    current = np.sum(np.asarray(solution.current_density) ** 2, axis=1)
    voltages, currents = ({float(v) for v in (arguments.get(key) or {}).values()}
                          for key in ("prescribed_electric_potential", "inward_current"))
    if not np.any(current) or len(voltages) < 2 and not any(currents):
        return None                                            # a generator: no given current or voltage to be beyond an end
    _edges, bend = edge_bends(mesh, np.asarray(solution.thermal_conductivity, dtype=float),
                              current / np.asarray(solution.electrical_conductivity), temperature, prescribed, natural_faces(mesh.tagged_faces, arguments))
    hidden = float(np.max(np.abs(bend)))
    around = [float(v) for v in arguments["prescribed_temperature"].values()] + [
        float(ambient) for h, ambient in (arguments.get("convection") or {}).values() if h]
    lowest, highest = min(around, default=float(temperature.min())), float(temperature.max()) + hidden
    laws = [arguments[key] for key in ("electrical_conductivity", "thermal_conductivity", "seebeck_coefficient")]
    if not highest > lowest or feedback(mesh, laws, temperature, lowest, highest) <= FEEDBACK:
        return None
    try:
        left, alike = distance(arguments, mesh, np.asarray(solution.electric_potential, dtype=float), temperature)
    except ValueError:                                         # a system too ill-conditioned to tell
        return None
    return left, hidden / (highest - lowest), alike, hidden


def flag(doc, mesh, arguments, solution, prescribed):
    """Add the warning to ``doc`` for a steady solve: its mesh, galerkin ``arguments``, ``solution`` and faces of given temperature."""
    found = look(arguments, mesh, solution, prescribed)
    if found is None or found[0] is not None and not (found[2] > ALIKE and found[0] < HIDDEN * found[1] + NEAR):
        return
    from physmat.units import Diagnostic

    from .diagnostics import report_late
    name = next(iter(doc.si["physics"]))
    drive = "inward_current" if arguments.get("inward_current") else "prescribed_electric_potential"
    what = "current" if drive == "inward_current" else "voltage"
    if found[0] is None:
        report_late(doc, Diagnostic(CODE, f"physics.{name}.{drive}", (
            f"every temperature of this mesh is given, so it shows nothing of the rise inside the elements, about {found[3]:.3g} K or more, "
            f"and this {what} may have no steady state: beyond some {what} the heat of the current outgrows the cooling and the temperature "
            "runs away. Use at least 8 elements along the current between the given temperatures")))
        return
    where = f"not far above this {what} (by about {100 * found[0]:.2g} %, or some more)" if found[0] > 0 else f"at or below this {what}"
    report_late(doc, Diagnostic(CODE, f"physics.{name}.{drive}", (
        f"on this mesh the steady states end {where}: beyond the end the heat of the current outgrows the cooling and the temperature "
        f"runs away. One element hides {100 * found[1]:.2g} % of the temperature rise, so the true end may lie lower, and this {what} may "
        "have no steady state. Halve the elements along the current: if the solve still finds an answer, compare the highest temperature")))
