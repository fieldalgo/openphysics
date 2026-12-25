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
    """(E,) k / (rho c) of each element, m^2/s; a temperature table, or a k that depends on the direction,
    by its smallest k (which asks for the longest step)."""
    from .source_resolution import smallest
    from .thermal_conductivity_table import is_table, table_arrays

    def of(record):
        k = record["thermal_conductivity"]
        return (float(np.min(table_arrays(k)[1])) if is_table(k) else smallest(k)) / float(record["volumetric_heat_capacity"])
    by_region = np.array([of(materials[material_of[name]]) if name in material_of else np.nan for name in mesh.region_names])
    return by_region[np.asarray(mesh.regions, dtype=int)]


def _advice(nodes, cells, diffusivity, step):
    """``(shortest step, longest edge)``: the step that is long enough for every element, max h^2/(6 a) over them with the
    longest edge h of each and its diffusivity a, and the edge that ``step`` allows in the slowest of them."""
    corners = np.asarray(nodes, dtype=float)[np.asarray(cells, dtype=int)]
    edges = np.linalg.norm(corners[:, :, None] - corners[:, None, :], axis=-1).max(axis=(1, 2))
    diffusivity = np.broadcast_to(np.asarray(diffusivity, dtype=float), (len(edges),))
    return float(np.max(edges ** 2 / (6 * diffusivity))), float((6 * np.min(diffusivity) * step) ** 0.5)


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
    enough, edge = _advice(nodes, cells, diffusivity, step)
    return Diagnostic(CODE, "study.time", (
        f"at t = {float(time[k]):.6g} s a node is at {reached:.6g} K, {off[k]:.3g} K {'below' if cold else 'above'} the "
        f"{'lowest' if cold else 'highest'} initial, prescribed or ambient temperature so far ({limit[k]:.6g} K), which "
        f"conduction cannot give {'without a heat sink' if cold else 'without a heat source'}: the step of {step:.3g} s is too "
        "short for heat to cross an element, and the temperatures near it are wrong by about as much. Take steps of at least "
        f"{enough:.3g} s (h^2 / (6 k / (rho c)), h the longest edge of an element, the largest over the elements), or elements whose "
        f"edges are at most {edge:.3g} m where the temperature changes first"))


def add_range_note(docs, p, time, temperature, nodes, cells, diffusivity):
    """Append the note to each document that does not hold it yet."""
    from . import heat_checks
    note = range_note(p, time, temperature, nodes, cells, diffusivity)
    for doc in docs:
        heat_checks.judged(doc, heat_checks.RANGE, {"*"})
        if note is not None and note not in list(doc.diagnostics):
            doc.diagnostics.append(note)


def _changing(p):
    """Whether a prescribed temperature changes after the first step."""
    series = (np.atleast_1d(np.asarray(v, dtype=float))[1:] for v in (p.get("prescribed_temperature") or {}).values())
    return any(len(v) and np.ptp(v) > 0 for v in series)


def slowest_diffusivity(materials, material_of):
    """The smallest k (of a table, its smallest value) over the largest rho c of the materials in use, m^2/s: no body made of them
    lets heat through more slowly."""
    from .source_resolution import smallest
    from .thermal_conductivity_table import is_table, table_arrays
    used = [materials[m] for m in set(material_of.values())]
    k = [float(np.min(table_arrays(v)[1])) if is_table(v) else smallest(v) for v in (m["thermal_conductivity"] for m in used)]
    return min(k) / max(float(m["volumetric_heat_capacity"]) for m in used)


def add_time_note(docs, p, time, temperature, nodes, diffusivity, held, switches=None):
    """Append ``W-TIME-STEP`` (``time_step_error``) to each document that does not hold it yet. ``held``: the nodes whose
    temperature is given; with any, heat crosses the body to them within 4 d^2 / (pi^2 k / (rho c)), d its diagonal, unless
    ``diffusivity`` is None (a contact resists the heat, so that no such time is known). ``switches``: the times at which the
    heating jumps, the document's ``heat_source_window`` where not given."""
    from .time_step_error import time_step_note
    temperature, nodes = np.asarray(temperature, dtype=float), np.asarray(nodes, dtype=float)
    given = np.zeros(temperature.shape[1], dtype=bool)
    given[np.asarray(held, dtype=int)] = True
    memory = None
    if given.any() and diffusivity is not None:
        memory = 4 * float(np.sum(np.ptp(nodes, axis=0) ** 2)) / (np.pi ** 2 * float(np.min(diffusivity)))
    lowest, highest = (float(v[-1]) for v in _limits(p, temperature))
    span = max(float(temperature.max()), highest) - min(float(temperature.min()), lowest)
    note = time_step_note(time, temperature, span=span, what="temperature", unit="K", memory=memory, exact=given,
                          changing=_changing(p),
                          switches=(p.get("heat_source_window") or ()) if switches is None else switches)
    for doc in docs:
        if note is not None and note not in list(doc.diagnostics):
            doc.diagnostics.append(note)
