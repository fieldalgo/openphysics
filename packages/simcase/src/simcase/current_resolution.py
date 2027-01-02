# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CURRENT-RESOLUTION`` of the steady current documents: a current that turns or crowds faster than the elements can follow.

Linear elements hold one current density each, so the current that leaves one through a side is not the one that enters the next,
and some leaves through an insulated side. In the exact answer none of it is lost. ``shares`` adds up h j^2/sigma of that lost
current over the sides of each element, as a share of the Joule power: the residual estimate of the energy error. With a voltage
between two terminals the error of the power is that of the resistance, and with a given current that of the voltage. It is read
off the solved field and nothing is solved again.

What a mesh cannot show is not seen: the sides of a polygon that stands for a circle count as the conductor's shape."""
from __future__ import annotations

import numpy as np

CODE = "W-CURRENT-RESOLUTION"
#: the sum over the sides over the true error. On 303 random conductors in 2D and 3D it was 4.0 in the middle and 2.5 to 5.2 for nine of ten
OVER = 4.0
#: the estimated relative error of the resistance above which it is reported. On the same conductors those more than 5 % off had at
#: least 0.036, those less than 1 % off at most 0.014: the limit lies between the two
LIMIT = 0.0225
#: how the error falls with the element size h at a corner that points into the conductor, h^(4/3); where the current is smooth it
#: falls faster
ORDER = 4.0 / 3.0

#: a power this many times that of the rounding of the potential is a current
ROUNDING = 1e6


def shares(mesh, conductivity, current_density, potential, held, given=(), sides=None):
    """(cells,) the share of the Joule power by which each element's part of the resistance is off, by estimate; zeros where no
    current flows.

    ``conductivity`` S/m and ``current_density`` A/m^2 of the cells, ``potential`` V and ``held``, the nodes of a fixed one,
    ``given`` ``[(edges, A/m^2)]`` the boundary edges of a plane mesh that take a given inward current density.
    ``sides``: the ``contact_without_area.Contacts`` of the mesh, where there are any already."""
    if sides is None:
        from .contact_without_area import Contacts
        sides = Contacts(mesh)
    nodes = np.asarray(mesh.nodes, dtype=float).T
    cells = sides.cells                                                                   # with their nodes in ascending order
    sigma, j = np.broadcast_to(np.asarray(conductivity, dtype=float), len(cells)), np.asarray(current_density, dtype=float).T
    best, most = float(sigma.max()), float(np.abs(j).max())
    if not most > 0:
        return np.zeros(len(cells))
    sigma, j = sigma / best, j / most                       # the estimate is a ratio, and the squares of very large values overflow
    dimension, n, c = len(nodes), nodes.shape[1], cells.T.copy()
    # the components of the sides' normals times their areas, out of a cell of positive orientation, but for the first side's,
    # which closes the cell
    start = [x[c[0]] for x in nodes]
    span = [[x[c[k]] - x0 for x, x0 in zip(nodes, start)] for k in range(1, dimension + 1)]
    if dimension == 2:
        (a, b), (d, e) = span
        normals = [[-e, d], [b, -a]]
    else:
        normals = [[-0.5 * (p[y] * q[z] - p[z] * q[y]) for y, z in ((1, 2), (2, 0), (0, 1))]
                   for p, q in ((span[1], span[2]), (span[2], span[0]), (span[0], span[1]))]
    normals.insert(0, [-sum(parts) for parts in zip(*normals)])
    size = -sum(u * v for u, v in zip(span[0], normals[1])) / dimension
    square = np.array([sum(v * v for v in normal) for normal in normals])                             # of each side's area
    out = np.array([sum(v * w for v, w in zip(normal, j)) for normal in normals]) * np.sign(size)       # A through each side
    size = np.abs(size)
    density = sum(w * w for w in j)
    power = float(np.sum(density * size / sigma))
    noise = (np.finfo(float).eps * float(np.abs(potential).max()) / dimension * (best / most)) ** 2
    if not power > ROUNDING * noise * float(np.sum(sigma * square.max(axis=0) / size)):
        return np.zeros(len(cells))
    # the sides between two cells, each as corner x cells + cell, from ``Contacts``, which counts cell x corners + corner
    one, two = sides.first // (dimension + 1), sides.second // (dimension + 1)
    first, second = ((f - cell * (dimension + 1)) * len(cells) + cell for f, cell in ((sides.first, one), (sides.second, two)))
    out, square = out.ravel(), square.ravel()
    lost = np.zeros(len(out))
    # h j^2/sigma over a side of area A between two cells, h = dimension x size / A the mean of their heights
    lost[first] = lost[second] = (out[first] + out[second]) ** 2 * (size[one] + size[two]) / (square[first] * (sigma[one] + sigma[two])) * (
        dimension / 4)
    alone = np.ones(len(out), dtype=bool)
    alone[first] = alone[second] = False
    alone = np.flatnonzero(alone)
    fixed = np.zeros(n, dtype=bool)
    fixed[np.asarray(held, dtype=np.int64)] = True
    corner, cell = np.divmod(alone, len(cells))
    ends = np.array([fixed[c[k, cell]] | (corner == k) for k in range(dimension + 1)])
    alone, cell, corner = (v[~ends.all(axis=0)] for v in (alone, cell, corner))
    leak = out[alone]
    for edges, inward in given:
        edges = np.sort(np.asarray(edges, dtype=np.int64).reshape(-1, 2), axis=1)
        ends = np.sort(c[(corner + np.array([[1], [2]])) % 3, cell], axis=0)
        leak += np.isin(ends[0] * n + ends[1], edges[:, 0] * n + edges[:, 1]) * (inward / most * np.sqrt(square[alone]))
    lost[alone] = leak ** 2 * dimension * size[cell] / (square[alone] * sigma[cell])
    return lost.reshape(dimension + 1, -1).sum(axis=0) / (OVER * power)


def finer(error) -> float:
    """How many times smaller the elements must be for an estimated ``error`` to fall below ``LIMIT``; an estimate above 1 tells
    no more than that the answer is wrong, and asks for what 1 does."""
    return 1.05 * (min(error, 1.0) / LIMIT) ** (1.0 / ORDER)


def unresolved_current(mesh, conductivity, current_density, potential, held, given=(), sides=None):
    """``(error, cell, longest, times)`` of a solved current that the mesh does not hold, or None: the estimated relative error of the
    resistance, above ``LIMIT``, the element that has the most of it with its longest edge in m, and ``finer``. The arguments are
    those of ``shares``."""
    part = shares(mesh, conductivity, current_density, potential, held, given, sides)
    error = float(part.sum())
    if not error > LIMIT:
        return None
    cell = int(np.argmax(part))
    x = np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.triangles if hasattr(mesh, "triangles") else mesh.tets)[cell]]
    return error, cell, float(np.sqrt(np.max(np.sum((x[:, None] - x[None]) ** 2, axis=2)))), finer(error)


def _advice(doc, there, times) -> tuple:
    """``(path, words)``: the sizes to ask for where an element of the size ``there`` m is, ``times`` smaller than now."""
    asked = doc.si.get("mesh") or {}
    if asked.get("subdivision_count"):
        from .electric_joule import MAX_TRIANGLES
        now = asked["subdivision_count"]
        counts = [int(np.ceil(times * count)) for count in now]
        if 2 * counts[0] * counts[1] <= MAX_TRIANGLES:
            return "mesh.subdivision_count", f"Use a mesh.subdivision_count of at least {counts}"
        most = (MAX_TRIANGLES / (2 * now[0] * now[1])) ** 0.5
        return "mesh.subdivision_count", (f"It would take a mesh.subdivision_count of {counts}, more than the {MAX_TRIANGLES:,} triangles a rectangle may have: "
                                          f"use up to {[max(count, int(most * count)) for count in now]}, and expect an error still")
    size = min(float(asked.get("element_size") or there), there)         # a narrow part, or a size of its own, has smaller elements
    return "mesh.element_size", (f"Use a mesh.element_size of at most {size / times:.2g} m, or elements {times:.2g} times smaller than now ({there:.2g} m) there and "
                                  "wherever else the current turns around a corner, by an element_size on the shape or in mesh.controls")


def flag(doc, mesh, electric, held, given=(), sides=None) -> None:
    """Add ``W-CURRENT-RESOLUTION`` to ``doc`` for a solved conduction ``electric`` of galerkin on ``mesh`` (``shares``), once, unless its
    conductors meet without an area, which is told already and spoils the same numbers."""
    from . import contact_without_area
    if any(d.code == contact_without_area.CODE for d in doc.diagnostics):
        return
    found = unresolved_current(mesh, electric.electrical_conductivity, electric.current_density, electric.electric_potential, held, given, sides)
    if found is None:
        return
    error, worst, there, times = found
    from physmat.units import Diagnostic

    from .diagnostics import report_late
    cells = np.asarray(mesh.triangles if hasattr(mesh, "triangles") else mesh.tets)
    at = np.asarray(mesh.nodes, dtype=float)[cells[worst]].mean(axis=0)
    names = getattr(mesh, "region_names", None)
    region = f" in region {names[int(mesh.regions[worst])]!r}" if names else ""
    path, advice = _advice(doc, there, times)
    report_late(doc, Diagnostic(CODE, path, (
        f"the current turns or crowds faster than the elements can follow: the resistance, and with it the current or the voltage and the "
        f"power, is off by {f'an estimated {100 * error:.2g} %' if error < 1 else 'more than 100 % by estimate'}, most of it near ({', '.join(f'{v:.4g}' for v in at)}) m{region}. {advice}")))
