# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-TRANSIENT-OVERSHOOT`` of the transient heat documents: a temperature that conduction cannot give.

Without a heat sink among the sources and fluxes no temperature falls below the lowest of the initial, prescribed and
ambient temperatures so far, and without a heat source none rises above the highest. The consistent mass matrix breaks this
where a step is too short for heat to cross an element: a body that is only heated then shows places colder than it started.
"""
from __future__ import annotations

import numpy as np

#: how far outside the range, over the run's temperature span, is reported (a choice, not measured)
RANGE_LIMIT = 0.01
CODE = "W-TRANSIENT-OVERSHOOT"


def _numbers(value):
    return [float(v) for v in (value.values() if isinstance(value, dict) else [value])] if value is not None else []


def _limits(p, temperature):
    """``(lowest, highest)`` (S,) of the initial, prescribed and ambient temperatures up to each time."""
    steps = len(temperature)
    given = [np.full(steps, temperature[0].min()), np.full(steps, temperature[0].max())]
    given += [np.broadcast_to(np.asarray(v, dtype=float), (steps,)) for v in (p.get("prescribed_temperature") or {}).values()]
    for key, strength in (("convection", "heat_transfer_coefficient"), ("radiation", "emissivity")):
        given += [np.full(steps, float(c["ambient_temperature"])) for c in (p.get(key) or {}).values()
                  if float(c[strength]) > 0]
    given = np.array(given)
    return np.minimum.accumulate(given.min(axis=0)), np.maximum.accumulate(given.max(axis=0))


def diffusivities(materials, material_of, mesh):
    """(E,) k / (rho c) of each element, m^2/s; a temperature table by its smallest k (which asks for the longest step)."""
    from .thermal_conductivity_table import is_table, table_arrays

    def of(record):
        k = record["thermal_conductivity"]
        return (float(np.min(table_arrays(k)[1])) if is_table(k) else float(k)) / float(record["volumetric_heat_capacity"])
    by_region = np.array([of(materials[material_of[name]]) if name in material_of else np.nan for name in mesh.region_names])
    return by_region[np.asarray(mesh.regions, dtype=int)]


def _longest_and_slowest(nodes, cells, diffusivity, node):
    """The longest edge and the smallest diffusivity of the elements at ``node``."""
    nodes, cells = np.asarray(nodes, dtype=float), np.asarray(cells, dtype=int)
    here = np.any(cells == node, axis=1)
    corners = nodes[cells[here]]
    edges = np.linalg.norm(corners[:, :, None] - corners[:, None, :], axis=-1)
    return float(edges.max()), float(np.min(np.broadcast_to(diffusivity, (len(cells),))[here]))


def range_note(p, time, temperature, nodes, cells, diffusivity):
    """The ``Diagnostic`` for a physics entry ``p`` (SI) and its solved ``temperature`` (S, N) at ``time``, or None.
    ``nodes`` (N, d) in m, ``cells`` the elements and ``diffusivity`` (E,) or one number, m^2/s, give the step it advises."""
    from physmat.units import Diagnostic
    temperature = np.asarray(temperature, dtype=float)
    lowest, highest = _limits(p, temperature)
    heat = _numbers(p.get("heat_source_density")) + _numbers(p.get("inward_heat_flux"))
    span = max(float(temperature.max()), float(highest[-1])) - min(float(temperature.min()), float(lowest[-1]))
    below = lowest - temperature.min(axis=1) if min(heat, default=0.0) >= 0 else np.zeros(len(temperature))
    above = temperature.max(axis=1) - highest if max(heat, default=0.0) <= 0 else np.zeros(len(temperature))
    cold = below.max() >= above.max()
    off, limit = (below, lowest) if cold else (above, highest)
    k = int(np.argmax(off))
    if not off[k] > RANGE_LIMIT * span:
        return None
    node = int(np.argmin(temperature[k]) if cold else np.argmax(temperature[k]))
    reached, step = temperature[k, node], float(time[k] - time[k - 1])
    longest, slowest = _longest_and_slowest(nodes, cells, diffusivity, node)
    return Diagnostic(CODE, "study.time", (
        f"at t = {float(time[k]):.6g} s a node is at {reached:.6g} K, {off[k]:.3g} K {'below' if cold else 'above'} the "
        f"{'lowest' if cold else 'highest'} initial, prescribed or ambient temperature so far ({limit[k]:.6g} K), which "
        f"conduction cannot give {'without a heat sink' if cold else 'without a heat source'}: the step of {step:.3g} s is too "
        "short for heat to cross an element, and the temperatures near it are wrong by about as much. Take steps of at least "
        f"{longest ** 2 / (6 * slowest):.3g} s there (h^2 / (6 k / (rho c)) with the longest element edge h = {longest:.3g} m), or "
        f"elements whose edges are at most {(6 * slowest * step) ** 0.5:.3g} m where the temperature changes first"))


def add_range_note(docs, p, time, temperature, nodes, cells, diffusivity):
    """Append the note to each document that does not hold it yet."""
    note = range_note(p, time, temperature, nodes, cells, diffusivity)
    for doc in docs:
        if note is not None and note not in doc.diagnostics:
            doc.diagnostics.append(note)
