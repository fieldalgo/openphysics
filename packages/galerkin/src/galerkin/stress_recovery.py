# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How much too stiff a solution on linear triangles or tetrahedra is, from its own stress.

The stress of a linear cell is constant. ``linear_cell_stiffness`` averages it to the nodes, within each material, and
compares the linear field between them with the constant one (Zienkiewicz and Zhu, 1987). Under given loads the energy of
a solution falls short of the true one by the energy of its error, so the difference tells how much too small the
deflections are, in bending on few cells as in a nearly incompressible material. See docs/packages/galerkin/stress_recovery.md.
"""
from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_array, csr_array
from scipy.sparse.csgraph import connected_components

from ._mechanics_kernels import PLANES
from ._public import refuse_text
from .core.checks import one_of

__all__ = ["LinearCellStiffness", "linear_cell_stiffness"]

#: a stress below this part of the largest one, or of E times displacement/size, is rounding
ROUNDING = 1e-9


@dataclass(frozen=True)
class LinearCellStiffness:
    """One connected body. ``deflection_ratio`` estimates the computed over the true deflection under given loads, 1 for a stress
    that linear cells hold; ``cells`` are its cell indices; ``stress`` is the root mean square of its stress (Pa);
    ``largest_poisson_ratio`` that of its materials."""

    deflection_ratio: float
    cells: np.ndarray
    stress: float
    largest_poisson_ratio: float


def _per_cell(mesh, value, name, count):
    if not isinstance(value, dict):
        return np.full(count, float(value))
    regions, names = np.asarray(mesh.regions), list(mesh.region_names)
    missing = sorted(set(np.unique(regions)) - {k for k, region in enumerate(names) if region in value})
    if missing:
        raise ValueError(f"{name}: no value for the region {names[missing[0]]!r}")
    return np.array([float(value.get(region, np.nan)) for region in names])[regions]


def linear_cell_stiffness(mesh, *, stress, youngs_modulus, poisson_ratio, plane=None, displacement=None):
    """The ``LinearCellStiffness`` of every connected body of a linear mesh, the stiffest first.

    mesh: a ``Mesh`` (triangles; plane 'stress' or 'strain') or a ``Mesh3D`` (plane None). stress: the solver's, one per cell:
    (T, 3) Pa in the order xx, yy, xy (further columns are ignored), or (T, 3, 3). youngs_modulus (Pa) and poisson_ratio:
    scalars or {region name: value}, isotropic. displacement (m, a row per node; further rows are ignored): with it a body that
    moves without strain gets ratio 1 instead of one from the rounding of its stress. A body whose stress is below 1e-9 of the
    largest body's gets 1 as well.

    The ratio is 1 - e/U, not below 0, with U the elastic energy of the stress and e that of its difference from the averaged
    one. It has no fitted constant. Under prescribed displacements the reactions are 1/ratio times too large,
    and in a thermal stress problem the elastic energy of the stress is. It is right to
    about 0.03 above 0.8 and to 0.2 below, but far too mild when a nearly incompressible body bends.
    """
    for name, value in (("stress", stress), ("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio), ("displacement", displacement)):
        refuse_text(name, value)
    solid = hasattr(mesh, "tets")
    cells = np.asarray(mesh.tets if solid else mesh.triangles, dtype=np.int64)
    if solid and plane is not None:
        raise ValueError("plane is for triangles; a Mesh3D takes none")
    if not solid:
        one_of(plane, PLANES, "plane")
    x, stress = np.asarray(mesh.nodes, dtype=float), np.asarray(stress, dtype=float)
    if solid and stress.shape != (len(cells), 3, 3) or not solid and (stress.ndim != 2 or stress.shape[0] != len(cells)
                                                                      or stress.shape[1] < 3):
        raise ValueError("stress must hold one value per cell of the mesh: (T, 3, 3) on tetrahedra, (T, 3) on triangles")
    if solid:
        stress = stress[:, (0, 1, 2, 1, 0, 0), (0, 1, 2, 2, 2, 1)]
    else:
        stress = stress[:, :3]
    young = _per_cell(mesh, youngs_modulus, "youngs_modulus", len(cells))
    poisson = _per_cell(mesh, poisson_ratio, "poisson_ratio", len(cells))
    normal, corners = (3, 4) if solid else (2, 3)
    stiff, ratio = (young/(1 - poisson**2), poisson/(1 - poisson)) if plane == "strain" else (young, poisson)
    side = [x[cells[:, k]] - x[cells[:, 0]] for k in range(1, corners)]
    size = np.abs(np.einsum("ti,ti->t", np.cross(side[0], side[1]), side[2]) if solid                # to a common factor
                  else side[0][:, 0]*side[1][:, 1] - side[0][:, 1]*side[1][:, 0])
    kind = young + 1j*poisson
    _, material = np.unique(kind, return_inverse=True) if np.any(kind != kind[:1]) else (None, np.zeros(len(cells), dtype=np.int64))
    node = cells + material.reshape(-1, 1)*len(x)                                         # averages stay within a material
    adjacent = csr_array((np.repeat(size, corners), (node.ravel(), np.repeat(np.arange(len(cells)), corners))),
                         shape=(int(node.max()) + 1, len(cells)))
    averaged = adjacent @ stress/np.maximum(adjacent.sum(axis=1), np.finfo(float).tiny)[:, None]

    def energy(s):
        """Twice the energy density times ``stiff`` of (T, components)."""
        trace = s[:, :normal].sum(axis=1)
        return (1 + ratio)*(np.einsum("ti,ti->t", s, s) + np.einsum("ti,ti->t", s[:, normal:], s[:, normal:])) - ratio*trace**2

    # int phi_i phi_j = volume (1 + delta_ij)/((d + 1)(d + 2))
    error, total = np.zeros(len(cells)), 0.0
    for k in range(corners):
        jump = averaged[node[:, k]] - stress
        error += energy(jump)
        total = total + jump
    size = size/size.max()
    error = size/stiff*(error + energy(total))/(corners*(corners + 1))
    held = size/stiff*energy(stress)

    links = coo_array((np.ones(cells[:, 1:].size), (np.repeat(cells[:, 0], corners - 1), cells[:, 1:].ravel())), shape=(len(x),)*2)
    body = connected_components(links, directed=False)[1][cells[:, 0]]
    square = np.sum(stress[:, :normal]**2, axis=1) + 2*np.sum(stress[:, normal:]**2, axis=1)
    parts = [np.flatnonzero(body == number) for number in np.unique(body)]
    level = [float(np.sqrt(np.average(square[mine], weights=size[mine]))) for mine in parts]
    found = []
    for mine, rms in zip(parts, level):
        whole, least = held[mine].sum(), max(level)
        if displacement is not None:
            nodes = np.unique(cells[mine])
            least = max(least, young[mine].max()*np.linalg.norm(np.asarray(displacement, dtype=float)[nodes], axis=1).max()
                        / np.linalg.norm(np.ptp(x[nodes], axis=0)))
        ratio = float(max(0.0, 1 - error[mine].sum()/whole)) if whole > 0 and rms > ROUNDING*least else 1.0
        found.append(LinearCellStiffness(ratio, mine, rms, float(poisson[mine].max())))
    return sorted(found, key=lambda one: one.deflection_ratio)
