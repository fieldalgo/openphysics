# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cartesian perfectly matched layer for the 3D time-harmonic electric field (``maxwell3d``, ``radiation3d``).

Internal module, consistent units: not part of galerkin's public API.

The layer is the coordinate stretching of ``galerkin.acoustics3d.PMLBox``: beyond the inner box along axis j,
s_j = 1 + i sigma_j / omega with sigma_j = sigma_max (xi / d)^2 (exp(-i omega t)); a point beyond the box on
two or three axes takes every stretching, and s_j = 1 elsewhere. With
Lambda = diag(s_y s_z / s_x, s_x s_z / s_y, s_x s_y / s_z), the stretched medium has eps = mu = Lambda
(relative), and the curl-curl form of vacuum becomes

    int (Lambda^-1 curl E) . curl F - k0^2 (Lambda E) . F dV,

complex symmetric like the unstretched form. Tetrahedra with every vertex in the inner box keep the exact
matrices of the unstretched form (``edge3d`` closed forms for Whitney edges, ``Nedelec2Space3D`` for order 2);
the other tetrahedra, which must be vacuum, are integrated with the Grundmann-Moeller degree-5 rule.
"""
import numpy as np
import scipy.sparse as sp

from ._cavity_common import C0 as _C0
from ._nedelec2_3d import TET_EDGES as _P2_EDGES, TET_FACES as _P2_FACES, VOLUME_POINTS as _P2_POINTS
from ._nedelec2_3d import VOLUME_WEIGHTS as _P2_WEIGHTS, _functions as _p2_functions
from .acoustics3d import PMLBox, _GM5, _pml_coefficients, _pml_setup, _stretch
from .core.spaces import TET_LOCAL_EDGES as _LOCAL_EDGES
from .core.tets import tet_gradients as _tet_gradients
from .edge3d import assemble_curlcurl_3d as _assemble_curlcurl_3d, assemble_edge_mass_3d as _assemble_edge_mass_3d

__all__ = ["PMLBox"]

_I = np.array([e[0] for e in _LOCAL_EDGES])
_J = np.array([e[1] for e in _LOCAL_EDGES])


class Layer:
    """A checked layer on a mesh: the stretching setup, the inner-tetrahedron mask and the layer tetrahedra."""

    def __init__(self, mesh, pml, eps, open_tags=()):
        if not isinstance(pml, PMLBox):
            raise TypeError("pml must be a galerkin.acoustics3d.PMLBox (also galerkin.maxwell3d.PMLBox)")
        self.setup = _pml_setup(pml, mesh)
        lower, upper, _, _, tol = self.setup
        corners = mesh.nodes[mesh.tets]
        self.inside = np.all((corners >= lower - tol) & (corners <= upper + tol), axis=(1, 2))
        self.outer = np.flatnonzero(~self.inside)
        if np.any(eps[self.outer] != 1.0):
            raise ValueError("the tetrahedra of the perfectly matched layer must be vacuum (relative_permittivity 1)")
        for tag in open_tags:
            points = mesh.nodes[np.asarray(mesh.tagged_faces[tag], dtype=int)].reshape(-1, 3)
            if np.any(points < lower - tol) or np.any(points > upper + tol):
                raise ValueError(f"face tag {tag!r} reaches into the perfectly matched layer: ports and absorbing "
                                 "faces must lie in the layer's inner box")


def _points(corners, bary):
    return np.einsum("qa,tad->tqd", bary, corners)                            # (T', Q, 3)


def _local(layer, k0, corners, volume, values, curls, bary, weights):
    """Element matrices (T', N, N) of the stretched form from values and curls (T', Q, N, 3) at the points."""
    lam, _ = _pml_coefficients(_stretch(layer.setup, _points(corners, bary), k0 * _C0))
    w = weights[None, :] * volume[:, None]                                    # (T', Q)
    stiff = np.einsum("tq,tqd,tqad,tqbd->tab", w, 1.0 / lam, curls, curls)
    mass = np.einsum("tq,tqd,tqad,tqbd->tab", w, lam, values, values)
    return stiff - k0 * k0 * mass


def whitney_layer_matrix(space, k0, layer):
    """The stretched form on the layer tetrahedra alone, (E, E) complex CSR, Whitney edges."""
    mesh, outer = space.mesh, layer.outer
    n = space.num_edges
    if not outer.size:
        return sp.csr_matrix((n, n), dtype=complex)
    grads, volume = _tet_gradients(mesh)
    g, volume = grads[outer], volume[outer]                                   # (T', 4, 3)
    bary, weights = _GM5
    signs = space.signs[outer]                                                # (T', 6)
    values = (bary[None, :, _I, None] * g[:, None, _J, :] - bary[None, :, _J, None] * g[:, None, _I, :])
    values = values * signs[:, None, :, None]                                 # (T', Q, 6, 3)
    curls = 2.0 * np.cross(g[:, _I, :], g[:, _J, :]) * signs[:, :, None]      # (T', 6, 3)
    curls = np.broadcast_to(curls[:, None], values.shape)
    local = _local(layer, k0, mesh.nodes[mesh.tets[outer]], volume, values, curls, bary, weights)
    te = space.tet_edges[outer]
    rows, cols = np.repeat(te, 6, axis=1).ravel(), np.tile(te, (1, 6)).ravel()
    return sp.coo_matrix((local.ravel(), (rows, cols)), shape=(n, n)).tocsr()


def whitney_system(space, k0, eps, layer):
    """The volume system of ``maxwell3d`` with the layer: exact matrices inside, the stretched form outside."""
    keep = layer.inside.astype(float)
    system = (_assemble_curlcurl_3d(space, keep)
              - k0 * k0 * _assemble_edge_mass_3d(space, eps.real * keep)).astype(complex)
    if np.any(eps.imag != 0.0):
        system = system - 1j * k0 * k0 * _assemble_edge_mass_3d(space, eps.imag * keep)
    return (system + whitney_layer_matrix(space, k0, layer)).tocsr()


def nedelec2_layer_matrix(space, k0, layer):
    """The stretched form on the layer tetrahedra alone, (N, N) complex CSR, second-order Nedelec."""
    mesh, outer = space.mesh, layer.outer
    n = space.num_dofs
    if not outer.size:
        return sp.csr_matrix((n, n), dtype=complex)
    grads, volume = _tet_gradients(mesh)
    order = np.argsort(mesh.tets, axis=1)[outer]                              # sorted local -> original local
    g = np.take_along_axis(grads[outer], order[:, :, None], axis=1)           # (T', 4, 3) sorted-vertex order
    values, curls = _p2_functions(_P2_POINTS[None, :, :], g[:, None, :, :], _P2_EDGES, _P2_FACES)
    corners = mesh.nodes[space.sorted_tets[outer]]                            # the rule's vertex order
    local = _local(layer, k0, corners, volume[outer], values, curls, _P2_POINTS, _P2_WEIGHTS)
    dofs = space.tet_dofs[outer]
    rows, cols = np.repeat(dofs, 20, axis=1).ravel(), np.tile(dofs, (1, 20)).ravel()
    return sp.coo_matrix((local.ravel(), (rows, cols)), shape=(n, n)).tocsr()


def nedelec2_system(space, k0, eps, layer):
    keep = layer.inside.astype(float)
    _, curls, volume = space._tet_tables()
    curlcurl = space._assemble(np.einsum("q,t,tqad,tqbd->tab", _P2_WEIGHTS, volume * keep, curls, curls))
    system = (curlcurl - k0 * k0 * space.mass(eps.real * keep)).astype(complex)
    if np.any(eps.imag != 0.0):
        system = system - 1j * k0 * k0 * space.mass(eps.imag * keep)
    return (system + nedelec2_layer_matrix(space, k0, layer)).tocsr()
