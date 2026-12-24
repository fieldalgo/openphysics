# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What the mesh leaves in the charges, flux linkages and energy of ``em.electrostatics2d`` and ``em.magnetostatics2d``, estimated for
``W-FIELD-RESOLUTION``.

A charge is a functional of the potential whose second solution is the conductor alone at 1 V, and a flux linkage one whose second
solution is the conductor alone with 1 A: the error is the product of the errors of both fields, each taken as the nodal average
less the element's own (``_electroquasistatic_errors``). The energy is off by the energy of the error itself."""
from __future__ import annotations

import numpy as np

from ._electroquasistatic_errors import SMALL, _Estimate, _size, _worst


class _View:
    """What ``_Estimate`` reads of a result."""

    def __init__(self, result, conductors):
        self.mesh, self.node_coordinates = result.mesh, np.asarray(result.mesh.nodes, dtype=float)
        self.cells = np.asarray(result.mesh.triangles, dtype=int)
        area = np.asarray(result.mesh.areas(), dtype=float)
        self.measure = area * 2 * np.pi * self.node_coordinates[self.cells, 0].mean(axis=1) if result.axisymmetric else area
        self.solver_arguments = {"conductors": conductors}

    def _measure(self):
        return self.measure


def _found(e, off, weight, energy, values, seconds, kind):
    found = {}
    if not energy > 0:
        return found
    error = e.product(off, off, weight) / 2
    _worst(found, "energy", [(_size(error) / energy, f"the {'stored' if kind == 'charge' else 'magnetic'} energy", error)], "", e.names)
    top = max((abs(v) for v in values.values()), default=0.0)
    parts = [(n, e.product(off, seconds[n], weight)) for n, v in values.items() if abs(v) > SMALL * top]
    _worst(found, kind, [(_size(error) / abs(values[n]), f"the {kind} of {n!r}", error) for n, error in parts], "", e.names)
    return found


def electrostatic(result) -> dict:
    """``{"energy" | "charge": (the estimated relative error, what it is of, the region that adds most, its share)}``."""
    from galerkin.electrostatics import solve_electrostatics
    from scipy.constants import epsilon_0
    a = result.solver_arguments
    held = {n: ids for n, (ids, _v) in a["conductors"].items()}
    e, weight = _Estimate(_View(result, a["conductors"])), epsilon_0 * np.asarray(result.solved.relative_permittivity, dtype=float)
    off = e.off(result.electric_field)
    *others, last = held
    seconds, rest = {}, np.zeros_like(off)
    for name in others:
        alone = solve_electrostatics(result.mesh, **{**a, "conductors": {n: (ids, float(n == name)) for n, ids in held.items()}})
        seconds[name] = e.off(np.asarray(alone.electric_field))
        rest -= seconds[name]
    seconds[last] = rest                        # all of them at 1 V make no field
    return _found(e, off, weight, result.stored_energy, result.charge, seconds, "charge")


def magnetostatic(result) -> dict:
    """``{"energy" | "flux linkage": ...}`` as ``electrostatic``."""
    from galerkin.magnetostatics import solve_magnetostatics
    from scipy.constants import mu_0
    a = result.solver_arguments
    e = _Estimate(_View(result, {"": (np.zeros(1, dtype=int), 0.0)}))              # its conductors are not used here
    weight = 1.0 / (mu_0 * np.asarray(result.solved.relative_permeability, dtype=float))
    walls = {tag: 0.0 for tag in a["prescribed_magnetic_vector_potential"] or {}} or None
    selections = {n: region for n, (region, _i) in (a["conductors"] or {}).items()}
    seconds = {}
    for name in selections:
        alone = solve_magnetostatics(result.mesh, **{**a, "prescribed_magnetic_vector_potential": walls, "conductors": {
            n: (region, float(n == name)) for n, region in selections.items()}})
        seconds[name] = e.off(np.asarray(alone.magnetic_flux_density))
    return _found(e, e.off(result.magnetic_flux_density), weight, result.magnetic_energy, result.flux_linkage, seconds, "flux linkage")
