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
from scipy.sparse import coo_array
from scipy.sparse.csgraph import connected_components

from ._mechanics_kernels import PLANES
from ._public import refuse_text
from .core.checks import one_of

__all__ = ["LinearCellStiffness", "linear_cell_stiffness"]

#: a stress below this part of the largest one, or of E times displacement/size, is rounding
ROUNDING = 1e-9
#: limits of ``LinearCellStiffness.hides_bending``, chosen on 477 piezoelectric strips and judged on others
HIDDEN_MATERIAL, HIDDEN_UNEVEN, HIDDEN_BENT = 0.975, 0.8, 0.065
#: a material with less than this part of its body's energy is not judged alone
NEGLIGIBLE = 1e-6
#: cells taken at once: arrays of every cell's components would be the largest of a big solve
BLOCK = 65536


@dataclass(frozen=True)
class LinearCellStiffness:
    """One connected body. ``deflection_ratio`` estimates the computed over the true deflection under given loads, 1 for a stress
    that linear cells hold; ``cells`` are its cell indices; ``stress`` is the root mean square of its stress (Pa);
    ``largest_poisson_ratio`` that of its materials, NaN with an ``elasticity_tensor``. ``held_share`` is the part of its elastic
    energy in cells with every node in ``held_nodes``, 1 when all its cells are: the ratio leaves them out and says nothing of
    them. ``material_ratio`` is the ratio of its worst material taken alone, and ``uneven_ratio`` that of the body with the energy of each
    region's mean stress left out: both fall far below ``deflection_ratio`` where most of the energy strains one material evenly and hides
    that the rest bends. ``bent_share`` is the part of its ``displacement`` (root mean square) that is not linear in the coordinates, 1 without
    a ``displacement``: small in a body that only stretches."""

    deflection_ratio: float
    cells: np.ndarray
    stress: float
    largest_poisson_ratio: float
    held_share: float = 0.0
    material_ratio: float = 1.0
    uneven_ratio: float = 1.0
    bent_share: float = 1.0

    @property
    def hides_bending(self) -> bool:
        """Whether a bending on too few cells is hidden in an even strain: ``material_ratio`` below 0.975, ``uneven_ratio`` below 0.8
        and ``bent_share`` above 0.065."""
        return self.material_ratio < HIDDEN_MATERIAL and self.uneven_ratio < HIDDEN_UNEVEN and self.bent_share > HIDDEN_BENT


def _per_cell(mesh, value, name, count):
    if not isinstance(value, dict):
        return np.full(count, float(value))
    regions, names = np.asarray(mesh.regions), list(mesh.region_names)
    missing = sorted(set(np.unique(regions)) - {k for k, region in enumerate(names) if region in value})
    if missing:
        raise ValueError(f"{name}: no value for the region {names[missing[0]]!r}")
    return np.array([float(value.get(region, np.nan)) for region in names])[regions]


def _per_cell_tensor(mesh, value, count):
    """``(largest diagonal entry, material number, tensor number)`` per cell of a (6, 6) stiffness or {region name: stiffness}, and
    the compliance of each tensor."""
    if isinstance(value, dict):
        numbers = _per_cell(mesh, {name: k for k, name in enumerate(value)}, "elasticity_tensor", count).astype(np.int64)
        tensors = np.array([np.asarray(v, dtype=float) for v in value.values()])
    else:
        numbers, tensors = np.zeros(count, dtype=np.int64), np.asarray(value, dtype=float)[None]
    if tensors.shape[1:] != (6, 6) or not np.isfinite(tensors).all():
        raise ValueError("elasticity_tensor must be a finite (6, 6) matrix or {region name: matrix}")
    if np.abs(tensors - np.swapaxes(tensors, 1, 2)).max() > 1e-9*np.abs(tensors).max() or not (np.linalg.eigvalsh(tensors) > 0).all():
        raise ValueError("elasticity_tensor must be symmetric and positive definite")
    _, same = np.unique(tensors.reshape(len(tensors), 36), axis=0, return_inverse=True)
    largest = np.array([np.diag(t).max() for t in tensors])
    return largest[numbers], same.reshape(-1)[numbers], numbers, np.linalg.inv(tensors)


def _sums(at, values, count):
    """The sum of the ``values`` at each of ``count`` places, added as SciPy sums the rows of a sparse matrix (``np.add.reduceat``):
    another order moves the last bit."""
    order = np.argsort(at, kind="stable")
    at = at[order]
    first = np.flatnonzero(np.diff(at, prepend=-1))
    out = np.zeros(count)
    out[at[first]] = np.add.reduceat(values[order], first)
    return out


def linear_cell_stiffness(mesh, *, stress, youngs_modulus=None, poisson_ratio=None, elasticity_tensor=None, plane=None, displacement=None,
                          held_nodes=None):
    """The ``LinearCellStiffness`` of every connected body of a linear mesh, the stiffest first.

    mesh: a ``Mesh`` (triangles; plane 'stress' or 'strain') or a ``Mesh3D`` (plane None). stress: the solver's, one per cell:
    (T, 3) Pa in the order xx, yy, xy (further columns are ignored), or (T, 3, 3). youngs_modulus (Pa) and poisson_ratio:
    scalars or {region name: value}, isotropic. elasticity_tensor (Pa), in their place on a Mesh3D: a symmetric positive definite
    (6, 6) matrix on the strains xx, yy, zz, yz, xz, xy with engineering shear, or {region name: matrix}. displacement (m, a row per node; further rows are ignored): with it a body that
    moves without strain gets ratio 1 instead of one from the rounding of its stress. A body whose stress is below 1e-9 of the
    largest body's gets 1 as well. held_nodes: a boolean per node, True where every displacement component is prescribed. The strain
    of a cell with only such nodes is given and not solved for, and its stress can be uniform however wrong it is, so those cells
    are left out of the ratio; ``held_share`` says how much of the body they are. Without held_nodes every cell counts.

    The ratio is 1 - e/U, not below 0, with U the elastic energy of the stress and e that of its difference from the averaged
    one. It has no fitted constant. Under prescribed displacements the reactions are 1/ratio times too large,
    and in a thermal stress problem the elastic energy of the stress is. It is right to
    about 0.03 above 0.8 and to 0.2 below, but far too mild when a nearly incompressible body bends.
    """
    for name, value in (("stress", stress), ("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("elasticity_tensor", elasticity_tensor), ("displacement", displacement), ("held_nodes", held_nodes)):
        refuse_text(name, value)
    solid = hasattr(mesh, "tets")
    cells = np.asarray(mesh.tets if solid else mesh.triangles, dtype=np.int64)
    if solid and plane is not None:
        raise ValueError("plane is for triangles; a Mesh3D takes none")
    if not solid:
        one_of(plane, PLANES, "plane")
    if elasticity_tensor is None:
        if youngs_modulus is None or poisson_ratio is None:
            raise ValueError("give youngs_modulus and poisson_ratio, or an elasticity_tensor")
    elif youngs_modulus is not None or poisson_ratio is not None:
        raise ValueError("elasticity_tensor takes the place of youngs_modulus and poisson_ratio")
    elif not solid:
        raise ValueError("elasticity_tensor is for tetrahedra")
    x, stress = np.asarray(mesh.nodes, dtype=float), np.asarray(stress, dtype=float)
    if solid and stress.shape != (len(cells), 3, 3) or not solid and (stress.ndim != 2 or stress.shape[0] != len(cells)
                                                                      or stress.shape[1] < 3):
        raise ValueError("stress must hold one value per cell of the mesh: (T, 3, 3) on tetrahedra, (T, 3) on triangles")
    if held_nodes is not None:
        held_nodes = np.asarray(held_nodes)
        if held_nodes.dtype != bool or held_nodes.shape != (len(x),):
            raise ValueError("held_nodes must be one boolean per node of the mesh")
    if elasticity_tensor is None:
        young = _per_cell(mesh, youngs_modulus, "youngs_modulus", len(cells))
        poisson = _per_cell(mesh, poisson_ratio, "poisson_ratio", len(cells))
    else:
        young, material, tensor, compliance = _per_cell_tensor(mesh, elasticity_tensor, len(cells))
        poisson = np.full(len(cells), np.nan)
    normal, corners = (3, 4) if solid else (2, 3)
    stiff, ratio = (young/(1 - poisson**2), poisson/(1 - poisson)) if plane == "strain" else (young, poisson)
    if elasticity_tensor is None:
        kind = young + 1j*poisson
        _, material = np.unique(kind, return_inverse=True) if np.any(kind != kind[:1]) else (None, np.zeros(len(cells), dtype=np.int64))
        del kind
    rows = (int(material.max(initial=0)) + 1)*len(x)                                      # averages stay within a material
    blocks = [slice(start, start + BLOCK) for start in range(0, len(cells), BLOCK)]

    def components(block):
        return stress[block][:, (0, 1, 2, 1, 0, 0), (0, 1, 2, 2, 2, 1)] if solid else stress[block, :3]

    size, averaged = np.empty(len(cells)), np.zeros((rows, 6 if solid else 3))
    for block in blocks:
        here = cells[block]
        side = [x[here[:, k]] - x[here[:, 0]] for k in range(1, corners)]
        size[block] = np.abs(np.einsum("ti,ti->t", np.cross(side[0], side[1]), side[2]) if solid     # to a common factor
                             else side[0][:, 0]*side[1][:, 1] - side[0][:, 1]*side[1][:, 0])
        node, share = (here + material[block, None]*len(x)).ravel(), np.repeat(size[block], corners)
        for k, one in enumerate(components(block).T):
            np.add.at(averaged[:, k], node, share*np.repeat(one, corners))
    weight = _sums((cells + material[:, None]*len(x)).ravel(), np.repeat(size, corners), rows)
    averaged /= np.maximum(weight, np.finfo(float).tiny)[:, None]

    def energy(s, block):
        """Twice the energy density times ``stiff`` of the (T, components) of a block's cells."""
        if elasticity_tensor is not None:
            return stiff[block]*np.einsum("ti,tij,tj->t", s, compliance[tensor[block]], s, optimize=True)
        trace = s[:, :normal].sum(axis=1)
        return (1 + ratio[block])*(np.einsum("ti,ti->t", s, s) + np.einsum("ti,ti->t", s[:, normal:], s[:, normal:])) - ratio[block]*trace**2

    # int phi_i phi_j = volume (1 + delta_ij)/((d + 1)(d + 2))
    size = size/size.max()
    error, held, square = (np.empty(len(cells)) for _ in range(3))
    for block in blocks:
        s, node = components(block), cells[block] + material[block, None]*len(x)
        jumps, total = 0.0, 0.0
        for k in range(corners):
            jump = averaged[node[:, k]] - s
            jumps = jumps + energy(jump, block)
            total = total + jump
        error[block] = size[block]/stiff[block]*(jumps + energy(total, block))/(corners*(corners + 1))
        held[block] = size[block]/stiff[block]*energy(s, block)
        square[block] = np.sum(s[:, :normal]**2, axis=1) + 2*np.sum(s[:, normal:]**2, axis=1)

    def alone(mine, whole):
        """``material_ratio`` and ``uneven_ratio`` of a body's cells."""
        worst, uneven = 1.0, whole
        for number in np.unique(material[mine]):
            here = mine[material[mine] == number]
            own = held[here].sum()
            if own > NEGLIGIBLE*whole:
                worst = min(worst, 1 - error[here].sum()/own)
        for number in np.unique(layer[mine]):                    # two layers of one stiffness poled against each other are strained evenly, each its own way
            here = mine[layer[mine] == number]
            share = size[here]
            total = sum(share[k:k + BLOCK] @ components(here[k:k + BLOCK]) for k in range(0, len(here), BLOCK))
            uneven -= float(energy(total[None]/share.sum(), here[:1])[0])*share.sum()/stiff[here[0]]
        return float(max(0.0, worst)), float(max(0.0, 1 - error[mine].sum()/uneven)) if uneven > ROUNDING*whole else 1.0

    def bent(mine):
        """``bent_share`` of a body's cells, its nodes weighted by their volume."""
        moved, node = np.asarray(displacement, dtype=float), cells[mine]
        weight = np.sqrt(np.bincount(node.ravel(), np.repeat(size[mine], corners), len(x)))
        nodes = np.flatnonzero(weight)
        weight, moved, place = weight[nodes, None], moved[nodes], x[nodes] - x[nodes].mean(axis=0)
        linear = weight*np.column_stack([np.ones(len(nodes)), place/np.abs(place).max()])
        rest = weight*moved - linear @ np.linalg.lstsq(linear, weight*moved, rcond=None)[0]
        whole = np.linalg.norm(weight*moved)
        return float(np.linalg.norm(rest)/whole) if whole > 0 else 0.0

    regions = getattr(mesh, "regions", None)
    layer = material if regions is None else np.asarray(regions)
    links = coo_array((np.ones(cells[:, 1:].size, dtype=np.int8), (np.repeat(cells[:, 0], corners - 1), cells[:, 1:].ravel())),
                      shape=(len(x),)*2)
    body = connected_components(links, directed=False)[1][cells[:, 0]]
    parts = [np.flatnonzero(body == number) for number in np.unique(body)]
    level = [float(np.sqrt(np.average(square[mine], weights=size[mine]))) for mine in parts]
    found = []
    for mine, rms in zip(parts, level):
        whole, least = held[mine].sum(), max(level)
        solved, share = mine, 0.0                                                          # the cells whose strain was solved for
        if held_nodes is not None and (given := held_nodes[cells[mine]].all(axis=1)).any():
            solved = mine[~given]
            share = 1.0 if given.all() else float(held[mine[given]].sum()/whole) if whole > 0 else 0.0
            whole = held[solved].sum()
        if displacement is not None:
            nodes = np.unique(cells[mine])
            least = max(least, young[mine].max()*np.linalg.norm(np.asarray(displacement, dtype=float)[nodes], axis=1).max()
                        / np.linalg.norm(np.ptp(x[nodes], axis=0)))
        judged = whole > 0 and rms > ROUNDING*least
        deflection = float(max(0.0, 1 - error[solved].sum()/whole)) if judged else 1.0
        found.append(LinearCellStiffness(deflection, mine, rms, float(poisson[mine].max()), share, *(alone(solved, whole) if judged else (1.0, 1.0)),
                                         1.0 if displacement is None else bent(mine)))
    return sorted(found, key=lambda one: one.deflection_ratio)
