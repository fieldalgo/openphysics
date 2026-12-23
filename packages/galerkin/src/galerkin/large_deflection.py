# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How far the deflection of a linear elastic solution is from that of large-deformation theory, from one more linear solve.

A thin body whose ends cannot move in stretches as it bends, an arch loses its thrust, a pulled bar stiffens: linear theory
leaves all of it out, at rotations far below one. ``large_deflection_ratio`` takes the quadratic part of the strain of the
solution, lets the body relax it, and solves the cubic that is left for the amplitude (the initial post-buckling expansion of
Koiter, 1945, about the unloaded state). See docs/packages/galerkin/large_deflection.md.
"""
import math

import numpy as np
from scipy.sparse import coo_array
from scipy.sparse.linalg import splu

from . import _anisotropic3d
from ._elasticity3d import ElasticEquilibrium
from ._mechanics_kernels import PLANES
from ._public import refuse_text
from .core.checks import one_of

__all__ = ["large_deflection_ratio"]

#: while linear theory cannot be further off than about this, no second solve is made
NEGLIGIBLE = 0.1


def _gradients(x, cells):
    """d phi_a / d x_i (T, d + 1, d) of linear cells, and their sizes to a common factor."""
    edges = x[cells[:, 1:]] - x[cells[:, :1]]
    inner = np.linalg.inv(edges).swapaxes(1, 2)
    return np.concatenate([-inner.sum(axis=1, keepdims=True), inner], axis=1), np.abs(np.linalg.det(edges))


def _moduli(mesh, youngs_modulus, poisson_ratio, plane, count):
    def table(value, name):
        if not isinstance(value, dict):
            return np.array([float(value)]), np.zeros(count, dtype=np.int64)
        names, regions = list(mesh.region_names), np.asarray(mesh.regions)
        missing = sorted(set(np.unique(regions)) - {k for k, region in enumerate(names) if region in value})
        if missing:
            raise ValueError(f"{name}: no value for the region {names[missing[0]]!r}")
        return np.array([float(value.get(region, np.nan)) for region in names]), regions
    young, at = table(youngs_modulus, "youngs_modulus")
    poisson, there = table(poisson_ratio, "poisson_ratio")
    young, poisson = young[at], poisson[there]
    shear = young/(2*(1 + poisson))
    lame = young*poisson/((1 + poisson)*((1 - poisson) if plane == "stress" else (1 - 2*poisson)))
    return shear, lame


def _stiffness(shear, lame, normal):
    size = 6 if normal == 3 else 3
    out = np.zeros((len(shear), size, size))
    out[:, :normal, :normal] = lame[:, None, None]
    out[:, range(normal), range(normal)] += 2*shear[:, None]
    out[:, range(normal, size), range(normal, size)] = shear[:, None]
    return out


def _components(tensor):
    """Engineering components of symmetric tensors: xx, yy, xy, or xx, yy, zz, yz, xz, xy."""
    if tensor.shape[1] == 3:
        return _anisotropic3d.components(tensor)
    return np.column_stack([tensor[:, 0, 0], tensor[:, 1, 1], 2*tensor[:, 0, 1]])


def _relaxed(mesh, cells, gradients, size, stiffness, extra, held, direct_fallback):
    """The strain of the displacement that relaxes the strain ``extra`` most, with the ``held`` components at zero."""
    if cells.shape[1] == 4:
        system = ElasticEquilibrium(mesh, elasticity_tensor=stiffness, prescribed_displacement=dict.fromkeys(held, 0.0),
                                     direct_fallback=direct_fallback)
        return _components(np.asarray(system.fields(-extra)["strain"]))
    b = np.zeros((len(cells), 3, 6))
    b[:, 0, 0::2], b[:, 1, 1::2] = gradients[:, :, 0], gradients[:, :, 1]
    b[:, 2, 0::2], b[:, 2, 1::2] = gradients[:, :, 1], gradients[:, :, 0]
    force = np.einsum("t,tik,tij->tkj", size, b, stiffness)
    dofs = (2*cells[:, :, None] + np.arange(2)).reshape(len(cells), 6)
    count = 2*len(mesh.nodes)
    matrix = coo_array((np.einsum("tki,tij->tkj", force, b).ravel(), (np.repeat(dofs, 6, axis=1).ravel(), np.tile(dofs, 6).ravel())),
                       shape=(count, count)).tocsc()
    load = -np.bincount(dofs.ravel(), np.einsum("tki,ti->tk", force, extra).ravel(), count)
    loose = np.isin(np.arange(count), np.unique(cells)[:, None]*2 + np.arange(2))
    loose[[2*int(node) + int(axis) for node, axis in held]] = False
    free = np.flatnonzero(loose)
    motion = np.zeros(count)
    if len(free):
        motion[free] = splu(matrix[free][:, free], permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                            options={"SymmetricMode": True}).solve(load[free])
    return np.einsum("tik,tk->ti", b, motion[dofs])


def large_deflection_ratio(mesh, displacement, *, youngs_modulus, poisson_ratio, prescribed_displacement, plane=None,
                           direct_fallback=True):
    """The deflection of large-deformation theory over that of a linear solution, estimated; 1.0 without a second solve
    while the two cannot differ by more than about 5 %, inf when no equilibrium is found near the solution.

    mesh: a ``Mesh`` (triangles; plane 'stress' or 'strain') or ``Mesh3D`` (plane None), linear cells. displacement: the
    solution's, (N, d) m, under loads that keep their directions and supports that do not move. youngs_modulus (Pa) and
    poisson_ratio: scalars or {region name: value}, isotropic. prescribed_displacement: the solver's
    {(node, component): 0.0}. Not for thermal stress: a heated body's expansion hides its bending.
    direct_fallback: as in ``solve_elasticity_3d``, for the second solve on tetrahedra.
    """
    refuse_text("youngs_modulus", youngs_modulus)
    refuse_text("poisson_ratio", poisson_ratio)
    solid = hasattr(mesh, "tets")
    cells = np.asarray(mesh.tets if solid else mesh.triangles, dtype=np.int64)
    if solid and plane is not None:
        raise ValueError("plane is for triangles; a Mesh3D takes none")
    if not solid:
        one_of(plane, PLANES, "plane")
    d = cells.shape[1] - 1
    x, u = np.asarray(mesh.nodes, dtype=float)[:, :d], np.asarray(displacement, dtype=float)
    if u.shape != x.shape:
        raise ValueError("displacement must hold one row per node of the mesh")
    if any(float(value) for value in prescribed_displacement.values()):
        raise ValueError("prescribed_displacement must be zero: with a support that moves the deflection is not what changes")
    gradients, size = _gradients(x, cells)
    slope = np.einsum("tai,taj->tij", gradients[:, 1:], u[cells[:, 1:]] - u[cells[:, :1]])         # d u_j / d x_i
    strain = _components((slope + slope.swapaxes(1, 2))/2)
    extra = _components(np.einsum("tik,tjk->tij", slope, slope)/2)
    shear, lame = _moduli(mesh, youngs_modulus, poisson_ratio, plane, len(cells))

    def energy(a, b):
        return float(np.sum(size*(lame*a[:, :d].sum(axis=1)*b[:, :d].sum(axis=1) + 2*shear*np.einsum("ti,ti->t", a[:, :d], b[:, :d])
                                  + shear*np.einsum("ti,ti->t", a[:, d:], b[:, d:]))))

    whole = energy(strain, strain)
    if not whole > 0:
        return 1.0
    cubic = energy(strain, extra)/whole
    if 3*abs(cubic) + 2*(energy(extra, extra)/whole + cubic**2) < NEGLIGIBLE:
        return 1.0
    left = extra + _relaxed(mesh, cells, gradients, size, _stiffness(shear, lame, d), extra,
                            list(prescribed_displacement), direct_fallback)
    roots = np.roots([2*(energy(left, left)/whole + cubic**2), 3*cubic, 1, -1])
    real = roots[np.abs(roots.imag) < 1e-9*np.abs(roots)].real
    return float(real[real > 0].min()) if np.any(real > 0) else math.inf
