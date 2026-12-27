# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Picard loops of coupled solves on tetrahedra, with every solve handed in.

Internal module, consistent units: not part of galerkin's public API (the ``__all__``
of its public modules).

``steady_joule``, ``transient_joule`` and ``transient_thermoelastic`` are the loops of
simcase's ``solve_joule3d_coupled``, ``solve_transient_joule3d_coupled`` and
``solve_transient_thermoelastic3d_coupled`` (cad_document_v14.md section 9), moved here
unchanged so that another front end can run them. The caller hands in every solve, the
conductivity at a temperature, the transfers, its tolerances and its error classes for a
loop that does not converge and for a capacity that is not positive. A loop decides the
order of the calls, the stopping test and the relaxation. The two Joule loops also add the
Joule heat to the caller's heat source and gather the history. The thermo-elastic loop holds
more, as it did in simcase: it forms the thermoelastic heat
``-T0 beta (tr eps_k - tr eps_prev) / dt`` unless the caller gives ``thermo_heat``, finds
the tetrahedron whose capacity at constant strain is not positive, refuses a capacity that
changes under one factorization (a ``ValueError`` worded here, not handed in) and keeps or
drops each interval's structure. None keeps state between calls.

These are three of several loops, not the one algorithm of every coupled solve. The two
Joule loops test an absolute temperature change and a relative conductivity change before
they relax; the thermo-elastic loop relaxes first, solves the structure at the relaxed
temperature and then tests, with a displacement test beside the other two. Their contract
says so, where ``solve_transient_joule_heat_3d`` and
``solve_steady_temperature_joule_heat_3d`` check every node against a conductivity model
with a relative term, and the multiphysics document's loop (``fixed_point``) measures a
carried field against the relaxed value it replaces.
"""
import numpy as np


def _relative_change(a, b):
    keep = np.isfinite(a) & np.isfinite(b)
    if not keep.any():
        return 0.0
    a, b = a[keep], b[keep]
    return float(np.max(np.abs(a - b) / np.maximum(np.abs(a), np.abs(b))))


def _enter(phase, name):
    """``phase(name)`` as a loop enters a solve of that kind (``phase``: a timing callback, or None), so that a
    caller's clock charges each solve inside a coupled loop to its own phase."""
    if phase is not None:
        phase(name)


def steady_joule(T, base, *, conductivity, solve_electric, solve_heat, to_heat, tolerance_k,
                 conductivity_tolerance, iterations, relaxation, phase, error):
    """The steady Picard loop of an electric solve with sigma(T) and the heat solve heated by its Joule power.

    ``T`` is the first iterate (nodal, on the heat mesh) and ``base`` the heat source density per tetrahedron
    without the Joule heat. Callbacks: ``conductivity(T)`` gives sigma per electric tetrahedron at a nodal
    temperature of the heat mesh; ``solve_electric(sigma)`` gives ``(solution, version)`` with
    ``solution.joule_power_density``; ``to_heat(q)`` carries that density onto the heat mesh's tetrahedra;
    ``solve_heat(source)`` gives ``(solution, version)`` with ``solution.temperature``; ``phase(name)``, or
    None, is called as the loop enters its ``electric`` and ``heat`` solves.

    The loop stops when the largest undamped temperature update is at most ``tolerance_k`` and the largest
    relative change of sigma, ``|s1 - s0| / max(s1, s0)``, is at most ``conductivity_tolerance``; otherwise the
    next iterate is ``T + relaxation (T* - T)``. Returns ``(electric, heat_solution, history, versions,
    sigma)``: the electric solution at the sigma of the last iterate, the heat solution it gives, ``history``
    {"iterations", "temperature_change_k", "conductivity_change_rel"} (one entry per iteration), the two
    versions and that sigma. At ``iterations`` it raises ``error(iterations, temperature change, conductivity
    change)`` with the last iteration's changes."""
    changes, sigma_changes = [], []
    for k in range(1, int(iterations) + 1):
        sigma = conductivity(T)
        _enter(phase, "electric")
        electric, electric_version = solve_electric(sigma)
        source = base + to_heat(np.asarray(electric.joule_power_density, dtype=float))
        _enter(phase, "heat")
        solved, heat_version = solve_heat(source)
        T_star = np.asarray(solved.temperature, dtype=float)
        change = float(np.max(np.abs(T_star - T), initial=0.0))
        sigma_change = _relative_change(conductivity(T_star), sigma)
        changes.append(change)
        sigma_changes.append(sigma_change)
        if change <= tolerance_k and sigma_change <= conductivity_tolerance:
            history = dict(iterations=k, temperature_change_k=changes, conductivity_change_rel=sigma_changes)
            return electric, solved, history, dict(electric=electric_version, heat=heat_version), sigma
        T = T + float(relaxation) * (T_star - T)
    raise error(iterations, changes[-1], sigma_changes[-1])


def transient_joule(base, *, conductivity, solve_electric, to_heat, run_heat, tolerance_k, conductivity_tolerance,
                    iterations, relaxation, phase, report, error):
    """The transient form of ``steady_joule``: one Picard loop per interval of a backward Euler heat solve.

    ``run_heat(interval)`` runs the transient heat solve and returns ``(solution, version, levels)``; it calls
    ``interval(index, start, attempt)`` once per interval with that interval's starting temperature and
    ``attempt(density)``, which gives a trial with ``temperature`` for a heat source density per tetrahedron,
    and takes the trial returned as the interval's state. ``conductivity``, ``solve_electric``, ``to_heat``,
    ``phase`` and the stopping test are as for ``steady_joule``; ``report(interval)``, or None, is called after
    each interval (from 1). At ``iterations`` in an interval it raises ``error(iterations, temperature change,
    conductivity change, interval=...)``.

    Returns ``(temperatures (S, N), joule (S - 1, T) per interval, electric (the last interval's solution),
    history, levels, versions, sigma)``: ``history`` {"iterations", "temperature_change_k",
    "conductivity_change_rel"} one entry per interval (its count and its last changes)."""
    counts, last_changes, last_sigma, joules = [], [], [], []
    state = {}

    def interval(index, start, attempt):
        s = index + 1
        T = np.array(start, dtype=float)
        for k in range(1, int(iterations) + 1):
            sigma = conductivity(T)
            _enter(phase, "electric")
            electric, electric_version = solve_electric(sigma)
            joule = to_heat(np.asarray(electric.joule_power_density, dtype=float))
            _enter(phase, "heat")
            trial = attempt(base + joule)
            T_star = np.asarray(trial.temperature, dtype=float)
            change = float(np.max(np.abs(T_star - T), initial=0.0))
            sigma_change = _relative_change(conductivity(T_star), sigma)
            if change <= tolerance_k and sigma_change <= conductivity_tolerance:
                break
            if k == int(iterations):
                raise error(iterations, change, sigma_change, interval=s)
            T = T + float(relaxation) * (T_star - T)
        counts.append(k)
        last_changes.append(change)
        last_sigma.append(sigma_change)
        joules.append(joule)
        state.update(electric=electric, electric_version=electric_version, sigma=sigma)
        if report:
            report(s)
        return trial

    solved, heat_version, levels = run_heat(interval)
    history = np.asarray(solved.temperature, dtype=float)
    versions = dict(electric=state["electric_version"], heat=heat_version)
    out = dict(iterations=counts, temperature_change_k=last_changes, conductivity_change_rel=last_sigma)
    return history, np.array(joules), state["electric"], out, np.asarray(levels), versions, state["sigma"]


def transient_thermoelastic(mesh, times, initial_temperature, *, heat_step, elastic, moduli, rho_c, reference_kelvin,
                            base_source, electric, tolerance_k, iterations, relaxation, report, heat_run, phase, keep,
                            thermo_heat, strain_capacity, conductivity_tolerance, displacement_tolerance,
                            displacement_floor, error, capacity_error):
    """The staggered Picard loop of coupled thermo-elasticity on backward Euler ``times``, one loop per interval:
    the heat step with the thermoelastic heat, then the structure at the relaxed temperature (and, with
    ``electric``, the electric solve first). The loop of simcase's ``solve_transient_thermoelastic3d_coupled``
    (cad_document_v14.md section 9), moved here unchanged; that function documents the callbacks, the stopping
    test and what is returned.

    Handed in beside them: ``strain_capacity(rho_c, reference_kelvin, alpha, beta)``, the capacity at constant
    strain per tetrahedron; the three tolerances of the stopping test (``conductivity_tolerance``,
    ``displacement_tolerance`` relative to the largest displacement, ``displacement_floor``); ``error``, raised
    as ``error(iterations, temperature change, conductivity change, interval=...)`` with
    ``displacement_change_rel`` set on it; and ``capacity_error(element, capacity, kelvin)``, raised where the
    capacity at constant strain is not positive."""
    times = np.asarray(times, dtype=float)
    t0 = float(reference_kelvin)
    base = np.zeros(mesh.num_tets) if base_source is None else np.asarray(base_source, dtype=float)
    rho_c = np.asarray(rho_c, dtype=float)
    T_prev = np.asarray(initial_temperature, dtype=float).copy()
    _enter(phase, "structure")          # the structure at the initial temperature is a structure solve too
    solution, trace_prev = elastic(T_prev)
    kept = (lambda s: True) if keep is None else (lambda s: s in keep)
    temperatures, structures, sources, capacities, joules = [T_prev], [solution if kept(0) else None], [], [], []
    hist = dict(iterations=[], temperature_change_k=[], displacement_change_rel=[])
    if electric is not None:
        hist["conductivity_change_rel"] = []
    state = dict(T_prev=T_prev, trace_prev=trace_prev, solution=solution)

    def advance(s, solve_heat):
        T_prev, trace_prev, solution = state["T_prev"], state["trace_prev"], state["solution"]
        dt = times[s] - times[s - 1]
        T_k, trace_k, u_k = T_prev.copy(), trace_prev, np.asarray(solution.displacement, dtype=float)
        for k in range(1, int(iterations) + 1):
            joule, sigma_change = None, 0.0
            if electric is not None:
                _enter(phase, "electric")
                joule, sigma, sigma_at = electric(T_k)
            alpha, beta = moduli(T_k)
            capacity = strain_capacity(rho_c, t0, alpha, beta)
            bad = np.flatnonzero(~(capacity > 0))
            if len(bad):
                e = bad[np.argmin(capacity[bad])]
                raise capacity_error(e, capacity[e], np.asarray(T_k)[np.asarray(mesh.tets)[e]].mean())
            if thermo_heat is None:
                thermo = -t0 * np.nan_to_num(beta) * np.nan_to_num(trace_k - trace_prev) / dt
            else:
                thermo = np.asarray(thermo_heat(T_k, trace_k, trace_prev, dt), dtype=float)
            source = base + thermo + (joule if joule is not None else 0.0)
            _enter(phase, "heat")
            T_star = np.asarray(solve_heat(T_prev, s, source, capacity), dtype=float)
            change = float(np.max(np.abs(T_star - T_k), initial=0.0))
            # the next iterate, relaxed, gives the structure (so that relaxation damps the thermoelastic heat too)
            T_next = T_k + float(relaxation) * (T_star - T_k)
            _enter(phase, "structure")
            new_solution, trace_star = elastic(T_next)
            u_star = np.asarray(new_solution.displacement, dtype=float)
            u_change = float(np.max(np.abs(u_star - u_k), initial=0.0))
            u_scale = float(np.max(np.abs(u_star), initial=0.0))
            u_rel = u_change / u_scale if u_scale > 0 else 0.0
            if electric is not None:
                sigma_change = _relative_change(sigma_at(T_star), sigma)
            done = (change <= tolerance_k and u_change <= max(displacement_tolerance * u_scale, displacement_floor)
                    and sigma_change <= conductivity_tolerance)
            if done:
                break
            if k == int(iterations):
                err = error(iterations, change, sigma_change, interval=s)
                err.displacement_change_rel = u_rel
                raise err
            T_k, trace_k, u_k = T_next, trace_star, u_star
        temperatures.append(T_star)
        structures.append(new_solution if kept(s) else None)
        sources.append(thermo)
        capacities.append(capacity)
        joules.append(joule)
        hist["iterations"].append(k)
        hist["temperature_change_k"].append(change)
        hist["displacement_change_rel"].append(u_rel)
        if electric is not None:
            hist["conductivity_change_rel"].append(sigma_change)
        state.update(T_prev=T_star, trace_prev=trace_star, solution=new_solution)
        if report:
            report(s)

    if heat_run is None:
        for s in range(1, len(times)):
            advance(s, lambda previous, s, source, capacity: heat_step(previous, times[s - 1], times[s], source, capacity))
    else:
        alpha0, beta0 = moduli(T_prev)
        fixed = strain_capacity(rho_c, t0, alpha0, beta0)
        bad = np.flatnonzero(~(fixed > 0))
        if len(bad):
            e = bad[np.argmin(fixed[bad])]
            raise capacity_error(e, fixed[e], T_prev[np.asarray(mesh.tets)[e]].mean())
        accepted = {}

        def attempted(attempt):
            def solve_heat(previous, s, source, capacity):
                if not np.array_equal(capacity, fixed):
                    raise ValueError("the capacity at constant strain changed under a fixed factorization")
                accepted["trial"] = attempt(source)
                return accepted["trial"].temperature
            return solve_heat

        def interval(index, start, attempt):
            advance(index + 1, attempted(attempt))
            return accepted["trial"]

        heat_run(times, T_prev, fixed, interval)
    return (np.array(temperatures), structures, np.array(sources), np.array(capacities),
            None if electric is None else np.array(joules), hist)
