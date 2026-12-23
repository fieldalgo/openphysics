# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Short waves on the surface of a strained solid that carries an electric field, and the surface motions a mesh resolves.

Internal to electrostatic_actuation. A ripple much shorter than the solid and the gap sees a half-space: the strained
solid on one side, a uniform field on the other. Neither has a length, so the voltage at which it loses its stiffness is
the same for every short wave and depends only on the local deformation gradient and the local pressure of the field.
A mesh cannot find that voltage: its shortest motions are never resolved, on no refinement. It is therefore evaluated
point by point here, and the motions of the mesh are used only where the mesh resolves them (``resolved_motions``).
"""
import numpy as np
import scipy.linalg

from ._p2_geometry import basis_gradients

CORNER = np.radians(30.0)          # a surface vertex that turns by more is a corner: the field or the stress is singular
LEFT_OUT = 2                       # surface edges left out on each side of a corner
WAVELENGTH = 2.0                   # the shortest resolved wavelength, in edges of the elements at the surface, place by place
_GAUSS = 0.5 + 0.5*np.array([-1.0, 1.0])/np.sqrt(3.0)


def _sign(B):
    """(matrix sign, converged) of a stack of matrices by Newton's iteration."""
    X, change = B, np.full(len(B), np.inf)
    with np.errstate(all="ignore"):
        for _ in range(60):
            try:
                Y = 0.5*(X + np.linalg.inv(X))
            except np.linalg.LinAlgError:
                return X, np.zeros(len(B), dtype=bool)
            change = np.max(np.abs(Y - X), axis=(1, 2))/np.maximum(np.max(np.abs(Y), axis=(1, 2)), 1e-300)
            X = Y
            if not np.any(change > 1e-13):
                break
    return X, change <= 1e-9


def short_wave_stiffness(A, F, pressure, tangent, inward):
    """(m,) the smallest eigenvalue of the surface stiffness of a short wave over its wavenumber (stress units).

    A (m, 2, 2, 2, 2): dP_iJ / dF_kL; F (m, 2, 2); pressure (m,): eps E^2 / 2 at the deformed surface; tangent and
    inward (m, 2): unit vectors of the reference surface, along it and into the solid. Waves that decay into the solid
    carry the impedance Z; the field adds -p (2 w w + ...) for the normal and tangential motion of the deformed surface.
    Minus infinity where the solid has no two decaying waves (it is unstable by itself)."""
    m = len(F)
    Q = np.einsum("miJkL,mJ,mL->mik", A, tangent, tangent)
    R = np.einsum("miJkL,mJ,mL->mik", A, tangent, inward)
    W = np.einsum("miJkL,mJ,mL->mik", A, inward, inward)
    K = np.zeros((m, 4, 4))
    K[:, 0, 2] = K[:, 1, 3] = 1.0
    K[:, 2:, :2], K[:, 2:, 2:] = -np.linalg.solve(W, Q), -np.linalg.solve(W, R + R.transpose(0, 2, 1))
    sign, fine = _sign(-1j*K)
    P = 0.5*(np.eye(4) + sign)                                  # onto the waves exp(i k (X + q Y)) with Im q > 0
    fine &= np.abs(np.trace(P, axis1=1, axis2=2) - 2.0) < 1e-6
    out = np.full(m, -np.inf)
    if not np.any(fine):
        return out
    P, R, W, F = P[fine], R[fine], W[fine], F[fine]
    G = P[:, 2:] @ np.linalg.pinv(P[:, :2])
    Z = -1j*(R.transpose(0, 2, 1) + W @ G)
    t = np.einsum("mij,mj->mi", F, tangent[fine])
    t /= np.linalg.norm(t, axis=1)[:, None]
    n = np.stack([t[:, 1], -t[:, 0]], axis=1)
    n *= -np.sign(np.einsum("mi,mij,mj->m", n, F, inward[fine]))[:, None]         # out of the deformed solid
    nt = n[:, :, None]*t[:, None, :]
    p = pressure[fine][:, None, None]
    H = Z - 2.0*p*n[:, :, None]*n[:, None, :] - 1j*p*(nt - nt.transpose(0, 2, 1))
    out[fine] = np.linalg.eigvalsh(H)[:, 0]                              # H is Hermitian: Z comes from an energy
    return out


def local_size(points, edges, *cells):
    """(E,) the longest edge of the elements at each surface edge, on both sides of the surface: those of any of ``cells``
    with a corner on one of its two ends, and their neighbours. The second ring matters where a mesh coarsens quickly
    away from a fine surface."""
    at_node = np.zeros(len(points))
    for block in cells:
        corners = block[:, :3]
        x = points[corners]
        longest = np.max(np.linalg.norm(x - np.roll(x, 1, axis=1), axis=2), axis=1)
        for k in range(3):
            np.maximum.at(at_node, corners[:, k], longest)
    first = at_node.copy()
    for block in cells:
        corners = block[:, :3]
        longest = np.max(first[corners], axis=1)
        for k in range(3):
            np.maximum.at(at_node, corners[:, k], longest)
    return np.max(at_node[edges[:, :2]], axis=1)


def resolved_motions(points, edges, dofs, free, size):
    """(D, m) orthonormal surface motions that the mesh resolves: locally, wavelengths of at least WAVELENGTH times ``size``.

    points: of every P2 dof; edges (E, 3): surface edges as (end, end, midpoint) dofs; dofs: the surface dofs; free
    (D, 2): the (component, dof) pairs that can move; size (E,): the length h of the elements at each edge, on both of its
    sides (a wave reaches as deep as it is long, so an element that is long into the solid or the gap resolves no more
    than one that is long on the surface). The motions of one component are the low modes of -(h^2 u')' = c u along the
    surface: their local wavelength is 2 pi h/sqrt(c), so one bound on c is the same bound on wavelengths over the
    elements everywhere, and parts of different size are judged each by their own elements."""
    at = {int(d): i for i, d in enumerate(dofs)}
    index = np.vectorize(at.__getitem__)(edges)
    h = np.linalg.norm(points[edges[:, 1]] - points[edges[:, 0]], axis=1)
    mass, stiff = np.zeros((2, len(dofs), len(dofs)))
    rows, cols = index[:, :, None], index[:, None, :]
    np.add.at(mass, (rows, cols), h[:, None, None]/30.0*np.array([[4, -1, 2], [-1, 4, 2], [2, 2, 16]]))
    np.add.at(stiff, (rows, cols), (size**2/(3.0*h))[:, None, None]*np.array([[7, 1, -8], [1, 7, -8], [-8, -8, 16]]))
    largest = 1.02*(2*np.pi/WAVELENGTH)**2            # the P2 modes of an even surface lie up to 1.3 % high
    blocks = np.zeros((len(free), 0))
    for k in (0, 1):
        mine = np.flatnonzero(free[:, 0] == k)
        if not len(mine):
            continue
        i = np.array([at[int(d)] for d in free[mine, 1]])
        values, modes = scipy.linalg.eigh(stiff[np.ix_(i, i)], mass[np.ix_(i, i)])
        block = np.zeros((len(free), max(1, int(np.sum(values <= largest)))))
        block[mine] = modes[:, :block.shape[1]]
        blocks = np.concatenate([blocks, block], axis=1)
    return np.linalg.qr(blocks)[0]


class SurfacePoints:
    """Two points on every surface edge away from corners, with the gradients of the solid's and the gap's elements."""

    def __init__(self, points, edges, solid_cells, field_cells):
        self.left_out = self._near_corners(points, edges)
        keep = edges[~self.left_out]
        self.count = 2*len(keep)
        self.solid, solid_middle = self._side(points, keep, solid_cells)
        self.field, _ = self._side(points, keep, field_cells)
        a, b = points[keep[:, 0]], points[keep[:, 1]]
        t = (b - a)/np.linalg.norm(b - a, axis=1)[:, None]
        n = np.stack([-t[:, 1], t[:, 0]], axis=1)
        n *= np.sign(np.einsum("ed,ed->e", n, solid_middle - a))[:, None]
        self.tangent, self.inward = np.repeat(t, 2, axis=0), np.repeat(n, 2, axis=0)

    @staticmethod
    def _near_corners(points, edges):
        ends = edges[:, :2]
        d = points[ends[:, 1]] - points[ends[:, 0]]
        d /= np.linalg.norm(d, axis=1)[:, None]
        touching = {}
        for e, pair in enumerate(ends.tolist()):
            for node, way in zip(pair, (1.0, -1.0)):
                touching.setdefault(node, []).append(way*d[e])  # out of the node
        reached = {k for k, v in touching.items()
                   if len(v) > 2 or (len(v) == 2 and np.dot(v[0], -v[1]) < np.cos(CORNER))}
        out = np.zeros(len(edges), dtype=bool)
        for _ in range(LEFT_OUT):
            out |= np.isin(ends, list(reached)).any(axis=1)
            reached |= set(ends[out].ravel().tolist())
        return out

    @staticmethod
    def _side(points, edges, cells):
        """((dofs (2E, 6), gradients (2E, 6, 2)), centroids (E, 2)) of the elements of ``cells`` on ``edges``."""
        where = {}
        for t, c in enumerate(cells[:, :3].tolist()):
            for i, j in ((0, 1), (1, 2), (2, 0)):
                where[c[i], c[j]] = where[c[j], c[i]] = (t, i, j) if c[i] < c[j] else (t, j, i)
        found = np.array([where[tuple(sorted(e))] for e in edges[:, :2].tolist()], dtype=int).reshape(-1, 3)
        t, first, second = found.T
        corners = points[cells[t, :3]]
        d1, d2 = corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]
        det = d1[:, 0]*d2[:, 1] - d1[:, 1]*d2[:, 0]
        g1 = np.stack([d2[:, 1], -d2[:, 0]], axis=1)/det[:, None]
        g2 = np.stack([-d1[:, 1], d1[:, 0]], axis=1)/det[:, None]
        grad = np.stack([-g1 - g2, g1, g2], axis=1)
        out = np.zeros((len(t), 2, 6, 2))
        for k in range(len(t)):
            bary = np.zeros((2, 3))
            bary[:, first[k]], bary[:, second[k]] = 1 - _GAUSS, _GAUSS
            out[k] = basis_gradients(grad[k:k + 1], bary)[0]
        return (np.repeat(cells[t], 2, axis=0), out.reshape(-1, 6, 2)), corners.mean(axis=1)

    @staticmethod
    def gradient(side, values):
        """(2E, 2) the gradient of a nodal field on one side of the surface."""
        dofs, grad = side
        return np.einsum("pi,pid->pd", values[dofs], grad)
