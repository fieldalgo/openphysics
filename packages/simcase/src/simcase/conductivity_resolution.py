# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CONDUCTIVITY-RESOLUTION`` of the steady heat and Joule documents: a conductivity that changes with temperature faster than
the elements can follow.

The solve takes one conductivity per element, that of its mean temperature. Where the table changes much between an element's
lowest and highest temperature this is not the mean conductivity over them, and the heat rate is wrong. The difference of the
two, weighted by k |grad T|^2 over the elements, tells the resolved solves from the others; it is not the error itself.

The electrical conductivity of a Joule document is taken in the same way. There the current follows from it: where the temperature
changes along the current the resistivities add up, across it the conductivities do (``conductance_error``)."""
from __future__ import annotations

from collections.abc import Mapping

import numpy as np

from .source_resolution import smallest

CODE = "W-CONDUCTIVITY-RESOLUTION"
#: the weighted difference above which it is reported. The two groups overlap: on 238 solves with random tables and prescribed
#: temperatures, judged by the heat rate, those more than 5 % off had at least 0.28, those less than 1 % off up to 0.33. The limit
#: lies below the first, so a few good solves warn. Transient 3D runs driven by a heat flux and judged by the heated face's
#: temperature were 5 % off or more at 0.012 to 0.20 (5 of 33 at steady state): there it misses.
DIFFERENCE_LIMIT = 0.25
#: temperatures at which the mean over an element's range is taken
SAMPLES = 33
#: the estimated relative error of the current above which the electrical conductivity is reported
CURRENT_LIMIT = 0.02


def differences(mesh, conductivity, temperature):
    """``(E,) |mean of k over the element's temperatures - k of its mean| |grad T|^2 V`` and ``(E,) k |grad T|^2 V``."""
    nodes, temperature = np.asarray(mesh.nodes, dtype=float), np.asarray(temperature, dtype=float)
    cells = np.asarray(mesh.tets if nodes.shape[1] == 3 else mesh.triangles, dtype=int)
    x, t = nodes[cells], temperature[cells]
    sides = x[:, 1:] - x[:, :1]
    gradient = np.linalg.solve(sides, (t[:, 1:] - t[:, :1])[..., None])[..., 0]
    weight = np.sum(gradient ** 2, axis=1) * np.abs(np.linalg.det(sides))
    taken, over = np.zeros(len(cells)), np.zeros(len(cells))
    laws = conductivity if isinstance(conductivity, Mapping) else {None: conductivity}
    for name, law in laws.items():
        here = np.ones(len(cells), dtype=bool) if name is None else \
            np.asarray(mesh.regions, dtype=int) == list(mesh.region_names).index(name)
        if not hasattr(law, "evaluate"):
            taken[here] = over[here] = smallest(law)
        elif here.any():
            low, high = t[here].min(axis=1), t[here].max(axis=1)
            taken[here] = law.evaluate(t[here].mean(axis=1))
            share = np.linspace(0.0, 1.0, SAMPLES)
            along = low + share[:, None] * (high - low)
            k = np.asarray(law.evaluate(along.ravel()), dtype=float).reshape(along.shape)
            over[here] = np.sum(0.5 * (k[1:] + k[:-1]), axis=0) / (SAMPLES - 1)
    return np.abs(over - taken) * weight, taken * weight


def flag(doc, mesh, arguments, temperature, region_materials):
    """Add the warning to ``doc`` for a solve's galerkin ``arguments`` and its nodal ``temperature`` (N,)."""
    conductivity = arguments["thermal_conductivity"]
    laws = conductivity.values() if isinstance(conductivity, Mapping) else [conductivity]
    if not any(hasattr(law, "evaluate") for law in laws):
        return
    difference, whole = differences(mesh, conductivity, temperature)
    total = float(whole.sum())
    if not total > 0 or not float(difference.sum()) > DIFFERENCE_LIMIT * total:
        return
    from physmat.units import Diagnostic
    worst = int(np.argmax(difference))
    cells = np.asarray(mesh.tets if np.asarray(mesh.nodes).shape[1] == 3 else mesh.triangles)
    around = np.asarray(temperature, dtype=float)[cells[worst]]
    region = mesh.region_names[int(mesh.regions[worst])] if getattr(mesh, "region_names", None) else None
    note = Diagnostic(CODE, f"materials.{region_materials.get(region)}.thermal_conductivity", (
        f"the conductivity changes too much within single elements (one in region {region!r} spans {around.min():.5g} to "
        f"{around.max():.5g} K): each element takes the conductivity of its mean temperature, and the heat rate can be off by several "
        "percent or far more. Use a smaller element_size where the temperature crosses the change, and compare the heat rates"))
    if note not in list(doc.diagnostics):
        doc.diagnostics.append(note)


def spread(corners, parts=6):
    """(P, corners) barycentric points over a triangle or tetrahedron, of equal weight: a lattice with ``parts`` points along each
    edge, drawn in towards the centre until the mean of every quadratic is exact."""
    counts = np.array([c for c in np.ndindex(*(parts,) * corners) if sum(c) == parts - 1], dtype=float)
    centred = (counts + 1.0 / corners) / parts - 1.0 / corners
    exact = (corners - 1) / (corners ** 2 * (corners + 1))                    # the variance of a barycentric coordinate
    return 1.0 / corners + centred * (exact / centred[:, 0].var()) ** 0.5


def conductance_error(mesh, conductivity, electric_field, temperature):
    """(E,) the share of the Joule power by which each element's conductance is off, because the element takes sigma at its mean
    temperature. Over its temperatures the mean of 1/sigma counts along the current and the mean of sigma across it."""
    nodes, temperature = np.asarray(mesh.nodes, dtype=float), np.asarray(temperature, dtype=float)
    cells = np.asarray(mesh.tets if nodes.shape[1] == 3 else mesh.triangles, dtype=int)
    field = np.asarray(electric_field, dtype=float)
    x, t = nodes[cells], temperature[cells]
    sides = x[:, 1:] - x[:, :1]
    gradient = np.linalg.solve(sides, (t[:, 1:] - t[:, :1])[..., None])[..., 0]
    size = np.sum(gradient ** 2, axis=1) * np.sum(field ** 2, axis=1)
    along = np.divide(np.sum(gradient * field, axis=1) ** 2, size, out=np.zeros(len(cells)), where=size > 0)
    power, off, points = np.zeros(len(cells)), np.zeros(len(cells)), spread(cells.shape[1])
    laws = conductivity if isinstance(conductivity, Mapping) else {None: conductivity}
    for name, law in laws.items():
        here = np.ones(len(cells), dtype=bool) if name is None else \
            np.asarray(mesh.regions, dtype=int) == list(mesh.region_names).index(name)
        if not here.any():
            continue
        if not hasattr(law, "evaluate"):
            power[here] = float(law)
            continue
        taken = np.asarray(law.evaluate(t[here].mean(axis=1)), dtype=float)
        across, series = np.zeros(len(taken)), np.zeros(len(taken))
        for point in points:                                          # one point of every element at a time
            sigma = np.asarray(law.evaluate(t[here] @ point), dtype=float)
            across += sigma / len(points)
            series += 1.0 / sigma / len(points)
        power[here] = taken
        off[here] = along[here] / (series * taken) + (1.0 - along[here]) * across / taken - 1.0
    power *= np.sum(field ** 2, axis=1) * np.abs(np.linalg.det(sides))
    total = float(power.sum())
    return off * power / total if total > 0 else np.zeros(len(cells))


def flag_electrical(doc, mesh, conductivity, electric_field, temperature, region_materials=None):
    """Add the warning for the electrical conductivity of a Joule solve to ``doc``; ``region_materials`` is None where the
    physics entry gives it."""
    laws = conductivity.values() if isinstance(conductivity, Mapping) else [conductivity]
    if not any(hasattr(law, "evaluate") for law in laws):
        return
    error = conductance_error(mesh, conductivity, electric_field, temperature)
    total = float(np.abs(error).sum())
    if not total > CURRENT_LIMIT:
        return
    from physmat.units import Diagnostic

    from .diagnostics import report_late
    worst = int(np.argmax(np.abs(error)))
    cells = np.asarray(mesh.tets if np.asarray(mesh.nodes).shape[1] == 3 else mesh.triangles)
    around = np.asarray(temperature, dtype=float)[cells[worst]]
    owner = f"physics.{next(iter(doc.si['physics']))}" if region_materials is None else \
        f"materials.{region_materials[mesh.region_names[int(mesh.regions[worst])]]}"
    report_late(doc, Diagnostic(CODE, f"{owner}.electrical_conductivity", (
        f"the electrical conductivity changes too much within single elements (one spans {around.min():.5g} to {around.max():.5g} K): each "
        f"element takes the conductivity of its mean temperature, which puts the current off by an estimated {100 * total:.2g} %. Use "
        f"elements {np.ceil(10 * 1.5 * (total / CURRENT_LIMIT) ** 0.5) / 10:.3g} times smaller where the temperature changes")))
