# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CONTACT-WITHOUT-AREA`` of ``flow.mhd2d``: liquids that meet at a point only among poorer ones.

The currents of this type pass through the sides of triangles, so nothing goes over a point and the current comes out too small, where
that of linear elements, which pass it over a node, comes out too large. The exact current of two squares that meet so lies between
the two, about ``NEAR`` of the way from the run's (measured on a checkerboard at ratios of 10 to 100). Where there is such a point the
potential is solved once more with linear elements, at the velocity of the run, and ``NEAR`` of the difference is the estimate of
the error. The answer is only read."""
from __future__ import annotations

import numpy as np

from .contact_without_area import CODE, Contacts

#: liquids that conduct less than the two that meet by more than this factor do not join them. Lower than that of the other kinds, as
#: the error is estimated and not taken from the contact: at a factor of 20 the current of a checkerboard is 7 to 14 % too small
RATIO = 5.0
#: where the exact current lies between that of the run (0) and that of linear elements (1)
NEAR = 0.3
#: an estimated error above this is told. Chosen on 56 random lattices, where 0.08 was the least estimate of an error above 10 % and
#: 0.054 the largest of one below 2 %
LIMIT = 0.06
#: an electrode with less than this share of the largest current is no measure
IDLE = 1e-3


def _linear(mesh, conductivity, drive, held, tied):
    """``(current density, nodal currents into the plane)`` of div sigma (-grad phi + drive) = 0 with linear elements on triangles; ``held``
    ``{node: V}``, ``tied`` [nodes] of electrodes at one unknown potential each."""
    from scipy.sparse import csr_matrix

    from galerkin.kernels import spsolve
    cells, x = np.asarray(mesh.triangles), np.asarray(mesh.nodes, dtype=float)
    p = x[cells]
    after, before = p[:, [1, 2, 0]], p[:, [2, 0, 1]]
    twice = (p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) - (p[:, 1, 1] - p[:, 0, 1]) * (p[:, 2, 0] - p[:, 0, 0])
    slopes = np.stack([after[:, :, 1] - before[:, :, 1], before[:, :, 0] - after[:, :, 0]], axis=2) / twice[:, None, None]
    weight = conductivity * np.abs(twice) / 2
    group = np.arange(len(x))
    for nodes in tied:
        group[nodes] = nodes[0]
    rows, columns = group[np.repeat(cells, 3, axis=1)], group[np.tile(cells, (1, 3))]
    stiffness = csr_matrix(((weight[:, None, None] * np.einsum("tid,tjd->tij", slopes, slopes)).ravel(), (rows.ravel(), columns.ravel())),
                           shape=(len(x), len(x)))
    load = np.bincount(group[cells].ravel(), weights=(weight[:, None] * np.einsum("tid,td->ti", slopes, drive)).ravel(), minlength=len(x))
    phi, fixed = np.zeros(len(x)), np.zeros(len(x), dtype=bool)
    for node, volts in held.items():
        phi[group[node]], fixed[group[node]] = volts, True
    used = np.zeros(len(x), dtype=bool)
    used[group[cells.ravel()]] = True
    free = np.flatnonzero(used & ~fixed)
    phi[free] = spsolve(stiffness[free][:, free].tocsc(), load[free] - stiffness[free][:, np.flatnonzero(fixed)] @ phi[fixed])
    phi = phi[group]
    density = conductivity[:, None] * (drive - np.einsum("ti,tid->td", phi[cells], slopes))
    return density, np.bincount(cells.ravel(), weights=-(np.abs(twice) / 2 * np.einsum("tid,td->it", slopes, density)).T.ravel(),
                                minlength=len(x))


def _drive(mesh, arguments, solved):
    """(M, 2) V/m: the mean of u x B in the plane, in each triangle; None where the field has no part normal to the plane."""
    field = arguments["magnetic_flux_density"]
    cells = np.asarray(mesh.triangles)
    middle = np.asarray(mesh.nodes, dtype=float)[cells].mean(axis=1)
    normal = np.broadcast_to(np.asarray(field(middle) if callable(field) else field, dtype=float), (len(cells), 3))[:, 2]
    if not normal.any():
        return None
    n = mesh.num_nodes
    edges = np.sort(np.asarray(solved.edges, dtype=np.int64), axis=1)
    keys = edges[:, 0] * n + edges[:, 1]
    order = np.argsort(keys)
    sides = np.sort(np.stack([cells, cells[:, [1, 2, 0]]], axis=2), axis=2)
    at = order[np.searchsorted(keys[order], sides[:, :, 0] * n + sides[:, :, 1])]
    velocity = np.asarray(solved.velocity, dtype=float)[n + at].mean(axis=1)       # of a quadratic field: the mean of its mid-edge values
    return np.stack([velocity[:, 1] * normal, -velocity[:, 0] * normal], axis=1)


def flag(doc, mesh, arguments, solved) -> bool:
    """Add the warning to ``doc``, a solved ``flow.mhd2d`` document; whether it was told. Only a potential given to an electrode drives a
    current in the plane: in a uniform field normal to it u x B is a gradient, which the potential takes up. Thin walls that
    conduct are not followed."""
    given = arguments.get("prescribed_electric_potential") or {}
    if not given or any(s > 0 for s in (arguments.get("wall_sheet_conductance") or {}).values()) or len(mesh.region_names or ()) < 2:
        return False
    sigma = arguments["electrical_conductivity"]
    sigma = (np.array([float(sigma[r]) for r in mesh.region_names])[np.asarray(mesh.regions)] if isinstance(sigma, dict)
             else np.full(len(mesh.triangles), float(sigma)))
    contacts = Contacts(mesh, RATIO)
    if contacts.none(sigma):
        return False
    drive = _drive(mesh, arguments, solved)
    if drive is None:
        return False
    held = {int(n): float(volts) for tag, volts in given.items() for n in np.unique(mesh.boundary_edges[tag])}
    groups = {"+".join(group): np.unique(np.concatenate([np.ravel(mesh.boundary_edges[tag]) for tag in group]))
              for group in arguments.get("floating_electrodes") or ()}
    density, inward = _linear(mesh, sigma, drive, held, list(groups.values()))
    run = {tag: float(solved.reaction_current_per_depth[tag]) for tag in given}
    linear = {tag: float(inward[np.unique(mesh.boundary_edges[tag])].sum()) for tag in given}
    largest = max((max(abs(run[tag]), abs(linear[tag])) for tag in given), default=0.0)
    pairs = [(run[tag], linear[tag], f"the current of {tag}") for tag in given
             if max(abs(run[tag]), abs(linear[tag])) > IDLE * largest]

    def error(pair):
        between = pair[0] + NEAR * (pair[1] - pair[0])
        return NEAR * abs(pair[1] - pair[0]) / max(abs(between), np.finfo(float).tiny)
    worst = max(pairs, key=error, default=None)
    if worst is None or not error(worst) > LIMIT:
        return False
    found = contacts.weight(sigma, density, {tag: np.unique(mesh.boundary_edges[tag]) for tag in given}, rounds=True)
    if found is None:
        return False
    from physmat.units import Diagnostic

    from .diagnostics import report_late
    _share, one, other, at, _end = found
    who = f"two parts of {one}" if one == other else f"{one} and {other}"
    (name, _entry), = doc.si["physics"].items()
    report_late(doc, Diagnostic(CODE, f"physics.{name}", (
        f"{who} meet at a point only near ({', '.join(f'{float(v):.4g}' for v in at)}) m, among liquids that conduct at least {RATIO:g} times less. "
        f"In this type no current goes over a point, so {worst[2]} comes out too small: it is {worst[0]:.4g} A/m here and {worst[1]:.4g} "
        f"A/m where the same elements let it over the point, and the exact one lies between, by estimate about "
        f"{100 * error(worst):.2g} % from this answer. Smaller elements help slowly. Draw the two so that they overlap or share a side there, or "
        "leave a gap between them")))
    return True
