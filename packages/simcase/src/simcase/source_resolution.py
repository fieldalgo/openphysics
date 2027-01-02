# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-SOURCE-RESOLUTION`` of the steady heat documents: heat generated in elements too thick to hold its temperature rise.

Heat generated uniformly in a layer of thickness h bends the temperature across it by q h^2/(8 k), but a linear element is
straight: the rise inside a heated layer one element thick is lost, and the heat is shared unevenly between its two faces.
The bend of each element, over the span of the temperatures, estimates how far the temperatures are off."""
from __future__ import annotations

from collections.abc import Mapping

import numpy as np

from .diagnostics import guarded_check

CODE = "W-SOURCE-RESOLUTION"
#: the bend of an element over the temperature span above which it is reported: the bend was 0.31 of the error or more
BEND_LIMIT = 0.015


def heights(nodes, cells):
    """(E,) the smallest height of each triangle or tetrahedron, m."""
    x = np.asarray(nodes, dtype=float)[np.asarray(cells, dtype=int)]
    if x.shape[1] == 3:
        a, b = x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]
        double = np.abs(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0])
        return double / np.max([np.linalg.norm(x[:, i] - x[:, j], axis=1) for i, j in ((0, 1), (1, 2), (2, 0))], axis=0)
    six = np.abs(np.einsum("ij,ij->i", x[:, 1] - x[:, 0], np.cross(x[:, 2] - x[:, 0], x[:, 3] - x[:, 0])))
    faces = [np.linalg.norm(np.cross(x[:, j] - x[:, i], x[:, k] - x[:, i]), axis=1)
             for i, j, k in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))]
    return six / np.max(faces, axis=0)                                  # 3 V / A, with 6 V and 2 A


def smallest(conductivity) -> float:
    """The smallest conductivity over the directions: a number, or one that depends on the direction, given as its values
    along the axes or as its matrix."""
    k = np.asarray(conductivity, dtype=float)
    return float(np.linalg.eigvalsh(0.5 * (k + k.T))[0]) if k.ndim == 2 else float(np.min(k))


def _by_element(value, mesh, count, temperature):
    """(E,) a value given once or per region (the smallest over the directions); a temperature table at each element's mean
    temperature."""
    if isinstance(value, Mapping):
        out, regions = np.zeros(count), np.asarray(mesh.regions, dtype=int)
        for i, name in enumerate(mesh.region_names):
            if name in value:
                here = regions == i
                out[here] = _by_element(value[name], mesh, count, temperature)[here]
        return out
    if hasattr(value, "evaluate"):
        return np.asarray(value.evaluate(temperature), dtype=float)
    return np.full(count, smallest(value))


def bends(mesh, conductivity, source, temperature):
    """(E,) q h^2/(8 k) of every element, K."""
    solid = np.asarray(mesh.nodes).shape[1] == 3
    cells = np.asarray(mesh.tets if solid else mesh.triangles, dtype=int)
    q = np.abs(_by_element(source, mesh, len(cells), None))
    out, hot = np.zeros(len(cells)), q > 0
    if hot.any():
        k = _by_element(conductivity, mesh, len(cells), np.asarray(temperature, dtype=float)[cells].mean(axis=1))
        out[hot] = q[hot] * heights(mesh.nodes, cells[hot]) ** 2 / (8.0 * k[hot])
    return out


def _main_axis(mesh, cells, temperature, here) -> int:
    """The axis along which the temperature changes most over the elements whose nodes are all ``here``."""
    inside = cells[np.isin(cells, here).all(axis=1)]
    x, t = np.asarray(mesh.nodes, dtype=float)[inside], temperature[inside]
    sides = x[:, 1:] - x[:, :1]
    gradient = np.linalg.solve(sides, (t[:, 1:] - t[:, :1])[..., None])[..., 0]
    return int(np.argmax(np.abs(np.linalg.det(sides)) @ np.abs(gradient)))


def ambients(entry):
    """The ambient temperatures, K, of a physics entry's convection, natural convection, radiation and enclosure radiation
    entries, but for those that carry no heat (a coefficient or emissivity of 0)."""
    found = []
    for tags in entry.values():
        for given in tags.values() if isinstance(tags, Mapping) else ():
            if isinstance(given, Mapping) and isinstance(given.get("ambient_temperature"), (int, float)) \
                    and given.get("heat_transfer_coefficient", 1.0) != 0 and given.get("emissivity", 1.0) != 0:
                found.append(float(given["ambient_temperature"]))
    return found


@guarded_check("The heat generated in one element")
def flag(doc, mesh, arguments, temperature):
    """Add the warning to ``doc`` for a solve's galerkin ``arguments`` and its nodal ``temperature`` (N,)."""
    source = arguments.get("heat_source_density")
    if not isinstance(source, (Mapping, int, float)):              # none, or the coupled kinds' source per element
        return
    temperature = np.asarray(temperature, dtype=float)
    bend = bends(mesh, arguments["thermal_conductivity"], source, temperature)
    name, entry = next(iter(doc.si["physics"].items()))
    around = ambients(entry)
    span = max([float(temperature.max()), *around]) - min([float(temperature.min()), *around])
    worst = int(np.argmax(bend))
    if not np.isfinite(bend[worst]) or not bend[worst] > BEND_LIMIT * span:
        return
    if span == 0 and np.abs(temperature[0]) + bend[worst] == np.abs(temperature[0]):
        return                                                                                    # less than the rounding of a temperature
    from physmat.units import Diagnostic
    regions = getattr(mesh, "region_names", None)
    region = regions[int(mesh.regions[worst])] if regions else None
    path = f"physics.{name}.heat_source_density"
    if isinstance(entry.get("heat_source_density"), dict) and region in entry["heat_source_density"]:
        path += f".{region}"
    cells = np.asarray(mesh.tets if np.asarray(mesh.nodes).shape[1] == 3 else mesh.triangles)
    height = float(heights(mesh.nodes, cells[worst:worst + 1])[0])
    here = np.unique(cells[np.asarray(mesh.regions, dtype=int) == int(mesh.regions[worst])] if regions else cells)
    extents = np.ptp(np.asarray(mesh.nodes, dtype=float)[here], axis=0)
    if span > 0:
        across = float(extents[_main_axis(mesh, cells, temperature, here)])
        share = f", {100 * bend[worst] / span:.3g} % of the temperature span of {span:.4g} K, and"
    else:                # one element between walls of one temperature: no node is free to rise, and the rise is at least the bend
        span, across = float(bend[worst]), float(extents.min())
        share = ". All nodes of the mesh have one temperature, and"
    finer = 1.25 * (bend[worst] / (BEND_LIMIT * span)) ** 0.5               # a margin: the span moves with the answer
    note = Diagnostic(CODE, path, (
        f"the heat generated in {f'region {region!r}' if region else 'the body'} bends the temperature by {bend[worst]:.3g} K within "
        f"one element ({height:.3g} m thick){share} a linear element "
        "is straight: the temperatures in and beside it are off by about as much. Use elements of about "
        f"{height / finer:.2g} m there: {int(np.ceil(across * finer / height - 1e-9))} or more along the heat flow, through its {across:.3g} m"))
    if note not in list(doc.diagnostics):
        doc.diagnostics.append(note)
