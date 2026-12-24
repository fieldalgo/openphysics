# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Sweeping preconditioned GMRES for galerkin.maxwell3d with a perfectly matched layer, orders 1 and 2
(solver="gmres").

Internal module, consistent units: not part of galerkin's public API. NumPy and SciPy only. The code also solves
systems without a layer; maxwell3d does not offer that for order 2, because the registered gate on the growth of the
iteration count with the mesh was missed there (docs/packages/galerkin/maxwell3d.md).

The mesh is cut into slabs across its longest axis, each SLAB_LAYERS elements thick, and every slab is extended by one
layer of elements on both sides. On the artificial faces this opens, the local problem carries the first-order
impedance condition of the local medium, n x curl E = -i k0 sqrt(eps_r) E_t (inside the matched layer, its image under
the coordinate stretching), so that a wave leaves the slab with little reflection. The local matrices come from the
assembly of ``maxwell3d`` itself on the slab's own sub-mesh; they are factored in single precision. One application of
the preconditioner solves the slabs one after the other, forward and then backward, each on the residual its
predecessors left, and adds each correction weighted by a partition of unity. It is used inside the right-preconditioned
restarted GMRES of ``galerkin._complex_gmres`` (restart RESTART, at most MAX_ITERATIONS iterations, zero start).

A small residual does not bound the error near a resonance. ||A^-1|| is therefore estimated from below by three steps
of inverse iteration from a fixed vector and from the solution, with the same solver at the relative tolerance
ESTIMATE_TOLERANCE, and a solve is accepted only when ||A^-1|| ||b - A x|| / ||x|| is at most ESTIMATE_FACTOR times the
relative tolerance, and never above LARGEST_ERROR. Everything else is refused with a ValueError; there is no silent fall back to the direct solver.
"""
from types import SimpleNamespace

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _complex_gmres
from . import _maxwell3d_pml as _pml
from ._cavity_common import wall_mass
from ._nedelec2_3d import FACE_POINTS, FACE_WEIGHTS, Nedelec2Space3D
from .core.spaces import EdgeSpace3D, edge_ids
from .mesh3d import Mesh3D

SLAB_LAYERS = 4
RESTART = 100
MAX_ITERATIONS = 1000
ESTIMATE_STEPS = 3
ESTIMATE_TOLERANCE = 1e-2
ESTIMATE_FACTOR = 1000.0
LARGEST_ERROR = 1e-2
#: a relative residual this small that still misses the tolerance is limited by rounding, not by the iteration
ROUNDING_RESIDUAL = 1e-12
#: a single-precision slab factor whose check solve leaves a larger relative residual is replaced by partial pivoting
SINGLE_RESIDUAL = 1e-3

#: the last solve's iterations, relative residual, estimate and slab count (read by tests)
LAST = {}

_TET_FACES = ((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2))
_TRIANGLE_EDGES = ((0, 1), (0, 2), (1, 2))


def _exterior(tets):
    """Faces of ``tets`` that belong to one tetrahedron, sorted node ids, and the tetrahedron of each."""
    faces = np.sort(tets[:, _TET_FACES], axis=2).reshape(-1, 3)
    _, first, count = np.unique(_keys(faces, int(tets.max()) + 1), return_index=True, return_counts=True)
    first = first[count == 1]
    return faces[first], first//4


def _keys(faces, num_nodes):
    return (faces[:, 0].astype(np.int64)*num_nodes + faces[:, 1])*num_nodes + faces[:, 2]


def slab_index(mesh):
    """Slab number of every tetrahedron. Position is measured in elements along the longest axis: the integral of 1/h,
    h the mean extent of the tetrahedra that cross a plane, so a slab is SLAB_LAYERS local elements thick on a graded
    mesh too."""
    axis = int(np.argmax(np.ptp(mesh.nodes, axis=0)))
    x = mesh.nodes[mesh.tets][:, :, axis]
    low, high = x.min(axis=1), x.max(axis=1)
    ends = np.unique(np.concatenate([low, high]))
    # nodes of one plane can differ by rounding: merge them
    ends = ends[np.concatenate([[True], np.diff(ends) > 1e-9*(ends[-1] - ends[0])])]
    first = _nearest(ends, low)
    last = _nearest(ends, high)
    extent = high - low
    count, total = np.zeros(len(ends)), np.zeros(len(ends))
    np.add.at(count, first, 1.0)
    np.add.at(count, last, -1.0)
    np.add.at(total, first, extent)
    np.add.at(total, last, -extent)
    crossing, extents = np.cumsum(count)[:-1], np.cumsum(total)[:-1]
    # elements per interval between neighbouring planes; none in a gap between separate parts of the mesh
    elements = np.where(crossing > 0, np.diff(ends)*crossing/np.where(crossing > 0, extents, 1.0), 0.0)
    position = np.concatenate([[0.0], np.cumsum(elements)])
    layer = np.floor(np.interp(x.mean(axis=1), ends, position)).astype(int)//SLAB_LAYERS
    return np.unique(layer, return_inverse=True)[1].reshape(-1)


def _nearest(ends, values):
    right = np.clip(np.searchsorted(ends, values), 1, len(ends) - 1)
    return np.where(values - ends[right - 1] <= ends[right] - values, right - 1, right)


class _Assembly:
    """The volume and boundary terms of the global problem, assembled on any set of its tetrahedra."""

    def __init__(self, mesh, space, k0, eps, surfaces, layer):
        self.mesh, self.space, self.k0, self.eps = mesh, space, k0, eps
        self.layer = layer
        self.first_order = isinstance(space, EdgeSpace3D)
        n = mesh.num_nodes
        self.outside = np.sort(_keys(_exterior(mesh.tets)[0], n))
        self.surfaces = [(_keys(np.sort(np.asarray(faces, dtype=int), axis=1), n), coefficient)
                         for faces, coefficient in surfaces]
        self.tet_dofs = space.tet_edges if self.first_order else space.tet_dofs
        self.num_dofs = space.num_edges if self.first_order else space.num_dofs

    def local(self, tets):
        """(global dofs, matrix) of the tetrahedra ``tets``, with the impedance condition on every face of theirs that
        is not on the boundary of the whole mesh. The sub-mesh keeps the order of the node ids, and with it the
        orientation of every edge and face."""
        used, inverse = np.unique(self.mesh.tets[tets], return_inverse=True)
        sub = Mesh3D(self.mesh.nodes[used], inverse.reshape(-1, 4))
        faces, owner = _exterior(sub.tets)
        keys = _keys(used[faces], self.mesh.num_nodes)
        cut = ~np.isin(keys, self.outside)
        space = EdgeSpace3D(sub) if self.first_order else Nedelec2Space3D(sub)
        matrix = self._volume(sub, space, tets)
        for surface, coefficient in self.surfaces:
            own = faces[np.isin(keys, surface)]
            if len(own):
                matrix = matrix + coefficient*(wall_mass(space, own) if self.first_order else space.face_mass(own))
        if cut.any():
            admittance = -1j*self.k0*np.sqrt(self.eps[tets[owner[cut]]].astype(complex))
            matrix = matrix + self._impedance(space, faces[cut], admittance)
        return self._global_dofs(space, used), matrix.tocsr()

    def _volume(self, sub, space, tets):
        eps = self.eps[tets]
        if self.layer is None:
            layer = SimpleNamespace(setup=None, inside=np.ones(len(tets), dtype=bool), outer=np.zeros(0, dtype=int))
        else:
            lower, upper, _, _, tol = self.layer.setup
            corners = sub.nodes[sub.tets]
            inside = np.all((corners >= lower - tol) & (corners <= upper + tol), axis=(1, 2))
            layer = SimpleNamespace(setup=self.layer.setup, inside=inside, outer=np.flatnonzero(~inside))
        if self.first_order:
            return _pml.whitney_system(space, self.k0, eps, layer)
        if layer.inside.any():
            return _pml.nedelec2_system(space, self.k0, eps, layer)
        return _pml.nedelec2_layer_matrix(space, self.k0, layer)

    def _global_dofs(self, space, used):
        if self.first_order:
            return edge_ids(self.space, used[space.edges])
        edges = edge_ids(self.space.edge_space, used[space.edge_space.edges])
        faces = 2*self.space.num_edges + 2*self.space.face_ids(used[space.faces])
        return np.concatenate([np.stack([2*edges, 2*edges + 1], axis=1).ravel(),
                               np.stack([faces, faces + 1], axis=1).ravel()])

    def _impedance(self, space, faces, admittance):
        """sum over faces of the admittance times int u_t . v_t dS. In the layer u and v are pulled back, S^-1 u, their
        part tangential to the stretched face is taken, and dS is the stretched area."""
        points = space.mesh.nodes[faces]
        if self.first_order:
            values, weights, dofs = _whitney_face_functions(space, faces, points)
            size = space.num_edges
        else:
            values, _, weights = space.face_functions(faces)
            dofs, size = space.face_dofs(faces), space.num_dofs
        if self.layer is not None:
            stretch = self.layer.stretching(points.mean(axis=1), self.k0)                              # (F, 3)
            normal = np.cross(points[:, 1] - points[:, 0], points[:, 2] - points[:, 0])
            normal = normal/np.linalg.norm(normal, axis=1)[:, None]/stretch
            length = np.sqrt((normal**2).sum(axis=1))                              # bilinear, not the Hermitian norm
            normal = normal/length[:, None]
            values = values/stretch[:, None, None]
            along = np.einsum("fqad,fd->fqa", values, normal)
            values = values - along[..., None]*normal[:, None, None]
            admittance = admittance*stretch.prod(axis=1)*length
        local = np.einsum("f,fq,fqad,fqbd->fab", admittance, weights, values, values)
        k = dofs.shape[1]
        rows, columns = np.repeat(dofs, k, axis=1).ravel(), np.tile(dofs, (1, k)).ravel()
        return sp.coo_matrix((local.ravel(), (rows, columns)), shape=(size, size)).tocsr()


def _whitney_face_functions(space, faces, points):
    """Tangential Whitney functions (F, Q, 3, 3) of sorted ``faces``, weights (F, Q) and edge ids (F, 3)."""
    a, b = points[:, 1] - points[:, 0], points[:, 2] - points[:, 0]
    inverse = np.linalg.pinv(np.stack([a, b], axis=2))                                                # (F, 2, 3)
    grads = np.stack([-inverse[:, 0] - inverse[:, 1], inverse[:, 0], inverse[:, 1]], axis=1)          # (F, 3, 3)
    values = np.stack([FACE_POINTS[None, :, i, None]*grads[:, None, j] - FACE_POINTS[None, :, j, None]*grads[:, None, i]
                       for i, j in _TRIANGLE_EDGES], axis=2)
    weights = 0.5*np.linalg.norm(np.cross(a, b), axis=1)[:, None]*FACE_WEIGHTS[None]
    pairs = np.concatenate([faces[:, list(edge)] for edge in _TRIANGLE_EDGES])
    return values, weights, edge_ids(space, pairs).reshape(3, -1).T


def _single_factor(matrix):
    """LU of a single-precision matrix in SuperLU's symmetric mode, or with partial pivoting when that fails."""
    try:
        lu = splu(matrix, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.01, options={"SymmetricMode": True})
        b = matrix @ np.exp(1j*np.arange(matrix.shape[0])).astype(np.complex64)
        x = lu.solve(b)
        if np.all(np.isfinite(x)) and np.linalg.norm(matrix @ x - b) <= SINGLE_RESIDUAL*np.linalg.norm(b):
            return lu
    except RuntimeError:
        pass
    return splu(matrix, permc_spec="MMD_AT_PLUS_A")


class _Sweep:
    """The preconditioner on the free unknowns: (rows, factor, weight, scale, matrix rows) per slab."""

    def __init__(self, assembly, free, matrix):
        position = np.full(assembly.num_dofs, -1)
        position[free] = np.arange(len(free))
        mesh = assembly.mesh
        slab = slab_index(mesh)
        covered = np.zeros(len(free))
        self.slabs = []
        for number in range(slab.max() + 1):
            core = np.flatnonzero(slab == number)
            touched = np.zeros(mesh.num_nodes, dtype=bool)
            touched[mesh.tets[core].ravel()] = True
            dofs, local = assembly.local(np.flatnonzero(touched[mesh.tets].any(axis=1)))
            keep = position[dofs] >= 0
            rows = position[dofs[keep]]
            if not len(rows):
                continue
            local = local[keep][:, keep].tocsc()
            scale = float(abs(local).max())
            in_core = np.zeros(assembly.num_dofs, dtype=bool)
            in_core[assembly.tet_dofs[core].ravel()] = True
            weight = in_core[dofs[keep]].astype(float)
            covered[rows] += weight
            try:
                lu = _single_factor((local/scale).astype(np.complex64))
            except RuntimeError as exc:
                raise ValueError("a slab of the sweeping preconditioner is singular; use solver=\"direct\"") from exc
            self.slabs.append([rows, lu, weight, scale, matrix[rows]])
        for entry in self.slabs:
            entry[2] = entry[2]/covered[entry[0]]

    def __call__(self, r):
        size = float(np.linalg.norm(r))
        z = np.zeros_like(r)
        if size == 0.0:
            return z
        r = r/size                                                                  # keeps single precision in range
        order = list(range(len(self.slabs)))
        for number in order + order[-2::-1]:
            rows, lu, weight, scale, matrix = self.slabs[number]
            left = (r[rows] - matrix @ z)/scale
            z[rows] += lu.solve(left.astype(np.complex64)).astype(complex)*weight
        return z*size


class SweepingFactor:
    """Stands where the LU of the free block stands in galerkin.maxwell3d: ``solve(b)`` by preconditioned GMRES;
    refuses (ValueError) a solve that does not converge or whose estimated error is too large."""

    def __init__(self, system, free, mesh, space, k0, eps, surfaces, layer, tolerance):
        self.matrix = system.tocsr()[free][:, free]
        self.apply = _Sweep(_Assembly(mesh, space, k0, eps, surfaces, layer), free, self.matrix)
        self.tolerance = tolerance
        self._from_fixed = None

    def _gmres(self, b, tolerance):
        return _complex_gmres.gmres(lambda v: self.matrix @ v, self.apply, b, tolerance, RESTART, MAX_ITERATIONS)

    def _inverse_norm(self, v):
        """Lower estimate of ||A^-1|| by inverse iteration from ``v``, and the iterations; None when an inner solve
        fails. A is complex symmetric, so A^-H v = conj(A^-1 conj(v)) and the steps alternate the two."""
        v, norm, count = v/np.linalg.norm(v), 0.0, 0
        for step in range(ESTIMATE_STEPS):
            rhs = np.conj(v) if step % 2 else v
            y, iterations = self._gmres(rhs, ESTIMATE_TOLERANCE)
            count += iterations
            if not np.all(np.isfinite(y)) or np.linalg.norm(rhs - self.matrix @ y) > ESTIMATE_TOLERANCE:
                return None, count
            norm = float(np.linalg.norm(y))
            v = (np.conj(y) if step % 2 else y)/norm
        return norm, count

    def solve(self, b):
        b = np.asarray(b, dtype=complex)
        norm_b = float(np.linalg.norm(b))
        LAST.clear()
        LAST.update(iterations=0, residual=0.0, error=None, slabs=len(self.apply.slabs))
        if norm_b == 0.0:
            return np.zeros_like(b)
        x, count = self._gmres(b, self.tolerance)
        absolute = float(np.linalg.norm(b - self.matrix @ x))
        LAST.update(iterations=count, residual=absolute/norm_b)
        if not np.all(np.isfinite(x)) or not absolute <= self.tolerance*norm_b:
            stopped = (f"GMRES stopped after {count} iterations at a relative residual of {absolute/norm_b:.3e}, above "
                       f"relative_tolerance ({self.tolerance:.1e})")
            if absolute <= ROUNDING_RESIDUAL*norm_b:
                raise ValueError(f"{stopped}: that is the level of rounding; use a relative_tolerance of "
                                 f"{ROUNDING_RESIDUAL:.0e} or more")
            raise ValueError(f"{stopped}: use solver=\"direct\", or a coarser mesh if the direct factor does not fit; "
                             "long paths through a lossless dielectric converge slowly or not at all")
        self._check(x, absolute)
        return x

    def _check(self, x, residual):
        if self._from_fixed is None:
            self._from_fixed = self._inverse_norm(np.exp(1j*np.arange(len(x))))
        fixed, count = self._from_fixed
        own, more = (None, 0) if fixed is None else self._inverse_norm(x)
        LAST.update(estimate_iterations=count + more)
        bound = min(ESTIMATE_FACTOR*self.tolerance, LARGEST_ERROR)
        if own is not None:
            error = max(fixed, own)*residual/float(np.linalg.norm(x))
            LAST.update(inverse_norm=max(fixed, own), error=error)
            if error <= bound:
                return
            found = f"the estimated relative error {error:.1e} is above {bound:.1e}"
        else:
            found = "the error estimate did not converge"
        raise ValueError(f"{found}: the frequency is at or near a resonance of the structure, where a small residual "
                         "does not bound the error; shift the frequency (by 1 % or more) or use solver=\"direct\"")
