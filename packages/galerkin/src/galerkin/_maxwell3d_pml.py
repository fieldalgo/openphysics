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
import warnings

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu as _splu

from ._cavity_common import C0 as _C0
from ._nedelec2_3d import TET_EDGES as _P2_EDGES, TET_FACES as _P2_FACES, VOLUME_POINTS as _P2_POINTS
from ._nedelec2_3d import VOLUME_WEIGHTS as _P2_WEIGHTS, local_functions as _p2_functions
from ._pivot_check import pivots_accepted as _pivots_accepted
from .acoustics3d import PMLBox
from .core.dissection import OrderedFactor, nested_dissection
from .core.spaces import TET_LOCAL_EDGES as _LOCAL_EDGES
from .core.tets import tet_gradients as _tet_gradients
from .edge3d import assemble_curlcurl_3d as _assemble_curlcurl_3d, assemble_edge_mass_3d as _assemble_edge_mass_3d

__all__ = ["AbsorbingLayerWarning", "PMLBox"]

#: fewer cells through the layer than this are reported (Whitney edges). A graded layer counts by its largest cells: the
#: thickness over the largest mean extent, along the normal, of the tetrahedra at one depth
LEAST_CELLS = 5.5
#: that count over the number of cells of the size asked for, on Gmsh meshes with 3 to 7 cells: 0.72 to 0.77
_GMSH_FACTOR = 0.74
_DEPTHS = 40


class AbsorbingLayerWarning(UserWarning):
    """Too few cells through a perfectly matched layer: it reflects, and the result depends on the box."""


#: the largest backward error ||A x - b|| / (||A|| ||x|| + ||b||) (max norms) accepted from the symmetric-mode
#: factor on its check solve; measured 8e-16 to 6e-15 on the PML and second-order cases
SYMMETRIC_BACKWARD_ERROR = 1e-10

_I = np.array([e[0] for e in _LOCAL_EDGES])
_J = np.array([e[1] for e in _LOCAL_EDGES])
#: the Grundmann-Moeller degree-5 rule (barycentric points (14, 4), weights summing to 1), as ``acoustics3d``'s
_GM5 = (_P2_POINTS, _P2_WEIGHTS)


def _pml_setup(pml, mesh):
    """(lower, upper, thickness (3, 2), sigma_max (3, 2) zero on sides without a layer, tolerance), with the mesh's
    extent checked against the box exactly as ``acoustics3d`` checks it."""
    lower, upper = np.array(pml.lower_corner_position), np.array(pml.upper_corner_position)
    thickness, sigma = np.ones((3, 2)), np.zeros((3, 2))
    layer = np.zeros((3, 2), dtype=bool)
    for side in pml.pml_thickness:
        axis, end = "xyz".index(side[0]), int(side[1])
        thickness[axis, end], sigma[axis, end] = pml.pml_thickness[side], pml.pml_absorption_rate[side]
        layer[axis, end] = True
    lo, hi = mesh.nodes.min(axis=0), mesh.nodes.max(axis=0)
    tol = 1e-9 * float(np.max(hi - lo))
    if np.any(lower < lo - tol) or np.any(upper > hi + tol):
        raise ValueError("the PML's inner box must lie inside the mesh's bounding box")
    extent = np.stack([lower - lo, hi - upper], axis=1)                       # (3, 2) beyond the inner box
    if np.any(~layer & (extent > tol)):
        raise ValueError("the mesh extends beyond the PML's inner box on a side without a layer")
    if np.any(layer & (np.abs(extent - thickness) > tol)):
        raise ValueError("pml_thickness must equal the mesh's extent beyond the inner box on every side with a layer")
    return lower, upper, thickness, sigma, tol


def _stretch(setup, x, omega):
    """(..., 3) complex s_j at points x (..., 3)."""
    lower, upper, thickness, sigma, _ = setup
    below = np.clip(lower - x, 0.0, None) / thickness[:, 0]
    above = np.clip(x - upper, 0.0, None) / thickness[:, 1]
    return 1.0 + 1j / omega * (sigma[:, 0] * below ** 2 + sigma[:, 1] * above ** 2)


def _pml_coefficients(s):
    """Lambda's diagonal (..., 3) and s_x s_y s_z (...,) from the stretchings (..., 3)."""
    volume = s[..., 0] * s[..., 1] * s[..., 2]
    return volume[..., None] / s ** 2, volume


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


def warn_thin_layer(layer, mesh, stacklevel):
    """One warning naming the side with the fewest cells through its layer, below LEAST_CELLS. Read over the
    face of the inner box, not over the layer's edges and corners. A side whose tetrahedra cross that face is not
    judged: their extent says nothing about the layer."""
    lower, upper, thickness, sigma, tolerance = layer.setup
    corners = mesh.nodes[mesh.tets[layer.outer]]                              # (T', 4, 3)
    centre = corners.mean(axis=1)
    within = (centre > lower) & (centre < upper)
    counts = {}
    for axis, end in zip(*np.nonzero(sigma > 0)):
        away = corners[:, :, axis] - upper[axis] if end else lower[axis] - corners[:, :, axis]
        beyond = centre[:, axis] > upper[axis] if end else centre[:, axis] < lower[axis]
        beyond &= np.delete(within, axis, axis=1).all(axis=1)
        if not beyond.any() or np.any(away[beyond].min(axis=1) < -tolerance):     # the mesh ignores the inner face
            continue
        near, far = away[beyond].min(axis=1), away[beyond].max(axis=1)
        depths = (np.arange(_DEPTHS) + 0.5) / _DEPTHS * thickness[axis, end]
        means, spreads = [], []
        for depth in depths:
            here = (far - near)[(near <= depth) & (far > depth)]
            if len(here):
                means.append(here.mean())
                spreads.append(np.ptp(here))
        regular = max(spreads) <= 1e-6 * thickness[axis, end]
        counts["xyz"[axis] + str(end)] = thickness[axis, end] / max(means) / (1.0 if regular else _GMSH_FACTOR)
    if not counts:
        return
    side = min(counts, key=counts.get)
    if counts[side] < LEAST_CELLS * (1 - 1e-9):
        warnings.warn(f"the perfectly matched layer has about {counts[side]:.2g} cells through its thickness on side {side!r}, "
                      "counted by its largest ones: it reflects, and input power or cross-sections can be wrong by 5 to "
                      "15 %. Use at least 6 even cells through the layer, where about 7 % remained for a sphere, and "
                      "compare two box sizes", AbsorbingLayerWarning, stacklevel=stacklevel)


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


def _p2_tables(space, tets):
    """Values and curls (T', Q, 20, 3) at the rule's points and volumes (T',) of the tetrahedra ``tets``."""
    grads, volume = _tet_gradients(space.mesh)
    order = np.argsort(space.mesh.tets, axis=1)[tets]                         # sorted local -> original local
    g = np.take_along_axis(grads[tets], order[:, :, None], axis=1)            # (T', 4, 3) sorted-vertex order
    values, curls = _p2_functions(_P2_POINTS[None, :, :], g[:, None, :, :], _P2_EDGES, _P2_FACES)
    return values, curls, volume[tets]


def _p2_assemble(space, tets, local):
    dofs = space.tet_dofs[tets]
    rows, cols = np.repeat(dofs, 20, axis=1).ravel(), np.tile(dofs, (1, 20)).ravel()
    return sp.coo_matrix((local.ravel(), (rows, cols)), shape=(space.num_dofs,) * 2).tocsr()


def nedelec2_layer_matrix(space, k0, layer):
    """The stretched form on the layer tetrahedra alone, (N, N) complex CSR, second-order Nedelec."""
    mesh, outer = space.mesh, layer.outer
    n = space.num_dofs
    if not outer.size:
        return sp.csr_matrix((n, n), dtype=complex)
    values, curls, volume = _p2_tables(space, outer)
    corners = mesh.nodes[space.sorted_tets[outer]]                            # the rule's vertex order
    local = _local(layer, k0, corners, volume, values, curls, _P2_POINTS, _P2_WEIGHTS)
    return _p2_assemble(space, outer, local)


def nedelec2_system(space, k0, eps, layer):
    keep = layer.inside.astype(float)
    inner = np.flatnonzero(layer.inside)
    _, curls, volume = _p2_tables(space, inner)
    curlcurl = _p2_assemble(space, inner, np.einsum("q,t,tqad,tqbd->tab", _P2_WEIGHTS, volume, curls, curls))
    system = (curlcurl - k0 * k0 * space.mass(eps.real * keep)).astype(complex)
    if np.any(eps.imag != 0.0):
        system = system - 1j * k0 * k0 * space.mass(eps.imag * keep)
    return (system + nedelec2_layer_matrix(space, k0, layer)).tocsr()


def _backward_error(matrix, lu):
    """Backward error of ``lu`` on A x = A v with v_k = exp(i k) (max norms); inf for a non-finite x."""
    v = np.exp(1j * np.arange(matrix.shape[0]))
    b = matrix @ v
    x = lu.solve(b)
    if not np.all(np.isfinite(x)):
        return np.inf
    scale = abs(matrix).sum(axis=1).max() * np.abs(x).max() + np.abs(b).max()
    return float(np.abs(matrix @ x - b).max() / scale)


def symmetric_factor(matrix, points, groups=None):
    """SuperLU's factor of a complex-symmetric CSC ``matrix`` in symmetric mode (diagonal pivots preferred,
    threshold 0.01), or, when that factor meets an exact zero pivot (RuntimeError), fails the pivot test or
    has a backward error above ``SYMMETRIC_BACKWARD_ERROR`` on its check solve, the factor with partial pivoting
    in the same ordering. Without pivoting a matrix can meet a zero pivot on one platform's floating-point order
    and not on another's. The symmetric factor eliminates in the order ``core.dissection`` makes from the
    positions ``points`` (N, 3) of the unknowns (``groups``: those at one point); partial pivoting keeps
    SuperLU's minimum degree. With ``groups`` (second order) the symmetric factor's solves take one step of
    iterative refinement: at some frequencies small diagonal pivots cost a flat mesh two or three digits, which the
    step gives back. First order loses less and stays without it: the greedy of ``sweep_scattering_3d``, whose
    snapshots become dependent sooner with it, then stopped short of its tolerance. The check solve is made
    without the step, so that it does not hide a wrong factor. A RuntimeError of the partial-pivoting factor
    propagates."""
    order = nested_dissection(matrix, points, groups)
    try:
        lu = OrderedFactor(_splu(matrix[order][:, order].tocsc(), permc_spec="NATURAL", diag_pivot_thresh=0.01,
                                 options={"SymmetricMode": True}), order)
    except RuntimeError:
        lu = None
    if lu is not None and _pivots_accepted(matrix, lu) and _backward_error(matrix, lu) <= SYMMETRIC_BACKWARD_ERROR:
        lu.refined = None if groups is None else matrix
        return lu
    return _splu(matrix, permc_spec="MMD_AT_PLUS_A")
