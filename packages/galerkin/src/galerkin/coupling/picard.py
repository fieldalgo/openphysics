# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Picard loops of coupled solves on tetrahedra: the iteration alone, every solve handed in.

Internal module, consistent units: not part of galerkin's public API (the ``__all__``
of its public modules).

``steady_joule`` is the loop of simcase's ``solve_joule3d_coupled`` (cad_document_v14.md
section 9), moved here unchanged so that another front end can run it. The caller hands in
the electric solve, the heat solve, the conductivity at a temperature, the transfer of the
Joule heat, its two tolerances and the exception it raises at the iteration limit; the loop
decides the order of the calls, the stopping test and the relaxation, and nothing else. It
keeps no state between calls.

This is one of several loops, not the one algorithm of every coupled solve: it tests an
absolute temperature change and a relative conductivity change before it relaxes, as its
contract says, where ``solve_transient_joule_heat_3d`` and
``solve_steady_temperature_joule_heat_3d`` check every node against a conductivity model
with a relative term, and the multiphysics document's loop (``fixed_point``) measures a
field between two sweeps.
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
