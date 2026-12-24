# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How far the strain of a P2 field on triangles is from its own nodal average, in an energy (package-private).

On straight triangles the gradient of a P2 field is linear in each cell and jumps between cells. Averaged at the vertices
by area it becomes continuous, and closer to the exact one where the field is smooth (Zienkiewicz and Zhu 1987). The
energy of the difference over that of the strain is a number of the mesh and the field alone: no new solve.
"""
import numpy as np

from . import _p2_geometry as _p2

__all__ = ["elastic_product", "fluid_shares", "green_strain", "recovery_shares", "strain_rate", "viscous_product"]


def strain_rate(gradient):
    """The symmetric part of a gradient (..., 2, 2)."""
    return (gradient + np.swapaxes(gradient, -1, -2))/2


def green_strain(gradient):
    """The Green-Lagrange strain (F^T F - I)/2 of a displacement gradient (..., 2, 2) [component, direction]. It is zero for
    a rotation, which the symmetric part of the gradient is not."""
    return strain_rate(gradient) + np.einsum("...ki,...kj->...ij", gradient, gradient)/2


def viscous_product(a, b):
    """a : b of symmetric tensors (..., 2, 2)."""
    return np.einsum("...cd,...cd->...", a, b)


def elastic_product(poisson_ratio):
    """The plane-strain elastic energy of two strains over the shear modulus: a:b + nu/(1 - 2 nu) tr a tr b."""
    ratio = poisson_ratio/(1 - 2*poisson_ratio)

    def product(a, b):
        return viscous_product(a, b) + ratio*np.trace(a, axis1=-2, axis2=-1)*np.trace(b, axis1=-2, axis2=-1)
    return product


def recovery_shares(mesh, edges, field, strain, product):
    """((T,), (T,), (T,), (T, 6, 2)): of each cell the energy, by ``product``, of the strain minus its nodal average and of the
    strain itself, the area, and the nodal values. ``field`` (N + E, 2) is numbered by ``edges``; ``strain`` maps a
    gradient to a symmetric tensor. Strains are taken at the corners and joined linearly, exact for a linear strain."""
    space = _p2.space(mesh)
    n = len(mesh.nodes)
    own = {tuple(e): n + k for k, e in enumerate(np.sort(np.asarray(edges), axis=1).tolist())}
    remap = np.arange(space.size)
    for k, e in enumerate(space.edges.tolist()):
        remap[n + k] = own[tuple(sorted(e))]
    values = np.asarray(field, dtype=float)[remap[space.cells]]
    grad, area, _b, _w, _p = _p2.affine_geometry(mesh)
    slopes = _p2.basis_gradients(grad, np.eye(3))                             # (T, 3, 6, 2) at the corners
    corner = strain(np.einsum("tqid,tic->tqcd", slopes, values))
    triangles = np.asarray(mesh.triangles)
    total, weight = np.zeros((n, 2, 2)), np.zeros(n)
    for k in range(3):
        np.add.at(total, triangles[:, k], area[:, None, None]*corner[:, k])
        np.add.at(weight, triangles[:, k], area)
    averaged = total/np.where(weight > 0, weight, 1.0)[:, None, None]
    mass = (np.ones((3, 3)) + np.eye(3))/12

    def energy(e):
        return area*np.einsum("ab,tab->t", mass, product(e[:, :, None], e[:, None, :]))
    return energy(corner - averaged[triangles]), energy(corner), area, values


def fluid_shares(mesh, edges, velocity, kinematic_viscosity):
    """(share, ratio) of a flow: the dissipation of the strain rate minus its average over the dissipation, and the
    dimensionless rho int |u|^2 |eps| / int 2 mu eps:eps, how strongly the flow carries momentum against viscosity."""
    error, size, area, values = recovery_shares(mesh, edges, velocity, strain_rate, viscous_product)
    if not size.sum() > 0:
        return 0.0, 0.0
    speed2 = np.sum(values[:, 3:].mean(axis=1)**2, axis=1)
    rate = np.sqrt(size/area)
    return (float(error.sum()/size.sum()),
            float(np.sum(area*speed2*rate)/(2*kinematic_viscosity*size.sum())))
