# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CONDUCTIVITY-RESOLUTION`` of the steady heat documents: a temperature table steeper than the elements can follow.

The solve takes one conductivity per element, that of its mean temperature. Where the table changes much between an element's
lowest and highest temperature this is not the mean conductivity over them, and the heat rate is wrong. The difference of the
two, weighted by k |grad T|^2 over the elements, tells the resolved solves from the others; it is not the error itself."""
from __future__ import annotations

from collections.abc import Mapping

import numpy as np

from .source_resolution import smallest

CODE = "W-CONDUCTIVITY-RESOLUTION"
#: the weighted difference above which it is reported. The two groups overlap: on 238 solves with random tables those more than
#: 5 % off had at least 0.28, those less than 1 % off up to 0.33. The limit lies below the first, so a few good solves warn.
DIFFERENCE_LIMIT = 0.25
#: temperatures at which the mean over an element's range is taken
SAMPLES = 33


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
