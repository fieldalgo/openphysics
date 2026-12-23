# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent staggered solve of an actuated 3D solid with scikit-fem: P2 on the moved, curved tetrahedra of the gap, forces from
the Maxwell stress over the whole gap, carried to the surface by its own uniform Laplace extension.

A force from the elements at the surface alone would be simpler, but at sharp edges, where the field is singular, it stays about 1 %
low on every mesh tried (docs/packages/galerkin/electrostatic_actuation3d.md)."""
import numpy as np
from scipy.constants import epsilon_0
from scipy.sparse.linalg import splu
from skfem import Basis, BilinearForm, ElementTetP2, ElementVector, LinearForm, MeshTet, MeshTet2, condense, solve
from skfem.helpers import ddot, dot, grad, trace, transpose


def staggered(mesh, solid, gap, held, wall, ground, *, E, nu, eps_r, volts, rounds=40, tolerance=1e-9):
    """The displacement (3, dofs) of the solid's P2 nodes and their positions. mesh: (points, tets); solid, gap: tet ids;
    held(x) and wall(x): (3, n) bool of the solid's held and the gap's still components; ground(x): (n,) bool."""
    points, tets = mesh
    def part(ids):
        used, new = np.unique(tets[ids], return_inverse=True)
        return MeshTet(points[used].T, new.reshape(-1, 4).T)
    ms, mg = part(solid), part(gap)
    bs, bg = Basis(ms, ElementVector(ElementTetP2()), intorder=4), Basis(mg, ElementTetP2(), intorder=4)
    scalar = Basis(ms, ElementTetP2(), intorder=4)
    lam, mu = E*nu/((1 + nu)*(1 - 2*nu)), E/(2*(1 + nu))
    xs, xg = scalar.doflocs, bg.doflocs
    key = lambda x: [tuple(v) for v in np.round(x.T/np.ptp(points)*1e9).astype(np.int64).tolist()]     # noqa: E731
    where = {k: i for i, k in enumerate(key(xs))}
    pairs = np.array([(i, where[k]) for i, k in enumerate(key(xg)) if k in where])
    earth = np.flatnonzero(ground(xg))
    # dofs of the vector basis by component and P2 node
    dof = np.empty((3, xs.shape[1]), dtype=int)
    vector = {(k, c): i for c in range(3) for i, k in zip(_component(bs, c), key(bs.doflocs[:, _component(bs, c)]))}
    for i, k in enumerate(key(xs)):
        dof[:, i] = [vector[k, c] for c in range(3)]
    fixed = np.concatenate([dof[c][held(xs)[c]] for c in range(3)])

    @BilinearForm
    def tangent(u, v, w):
        F = grad(w["now"]) + _eye(w)
        S = _stress(F)
        dE = lambda a: 0.5*(_mul(transpose(F), grad(a)) + _mul(transpose(grad(a)), F))       # noqa: E731
        return ddot(_mul(grad(u), S), grad(v)) + lam*trace(dE(u))*trace(dE(v)) + 2*mu*ddot(dE(u), dE(v))

    @LinearForm
    def internal(v, w):
        F = grad(w["now"]) + _eye(w)
        return ddot(_mul(F, _stress(F)), grad(v))

    def _stress(F):
        e = 0.5*(_mul(transpose(F), F) - _identity(F))
        return lam*trace(e)*_identity(F) + 2*mu*e
    laplace = BilinearForm(lambda u, v, w: dot(grad(u), grad(v))).assemble(bg)
    still = [np.unique(np.concatenate([np.flatnonzero(wall(xg)[c]), pairs[:, 0]])) for c in range(3)]
    u, moved = np.zeros(bs.N), np.zeros_like(xg)
    for turn in range(rounds):
        for c in range(3):
            y = np.zeros(bg.N)
            y[pairs[:, 0]] = u[dof[c][pairs[:, 1]]]
            moved[c] = solve(*condense(laplace, x=y, D=still[c]))
        mesh_now = MeshTet2((xg + moved)[:, _p2_order(bg)], MeshTet2.from_mesh(mg).t)
        now = Basis(mesh_now, ElementTetP2(), intorder=6)
        phi = np.zeros(now.N)
        same = _match(now, bg, xg)
        phi[same[pairs[:, 0]]] = volts
        electrodes = np.concatenate([same[pairs[:, 0]], same[earth]])
        phi = solve(*condense(BilinearForm(lambda p, q, w: dot(grad(p), grad(q))).assemble(now), x=phi, D=electrodes))
        load = np.zeros(bs.N)
        for c in range(3):
            pull = LinearForm(lambda q, w, c=c: epsilon_0*eps_r*(0.5*dot(grad(w["phi"]), grad(w["phi"]))*grad(q)[c]
                                                                  - dot(grad(w["phi"]), grad(q))*grad(w["phi"])[c])
                              ).assemble(now, phi=phi)
            pull = pull[same]
            moving = np.setdiff1d(np.arange(bg.N), still[c])
            inner = splu(laplace[moving][:, moving].tocsc()).solve(pull[moving])
            np.add.at(load, dof[c][pairs[:, 1]], pull[pairs[:, 0]] - (laplace[pairs[:, 0]][:, moving] @ inner))
        before = u.copy()
        for _ in range(12):
            r = internal.assemble(bs, now=u) - load
            step = solve(*condense(tangent.assemble(bs, now=u), -r, D=fixed), solver=lambda A, b: splu(A.tocsc()).solve(b))
            u = u + step
            if np.max(np.abs(step)) < 1e-12*np.ptp(points):
                break
        if np.max(np.abs(u - before)) <= tolerance*np.max(np.abs(u)):
            return u[dof], xs, turn
    raise RuntimeError("the staggered solve did not settle")


def _component(basis, c):
    """Dofs of one component of a vector P2 basis."""
    return np.sort(np.concatenate([basis.nodal_dofs[c].ravel(), basis.edge_dofs[c].ravel()]))


def _p2_order(basis):
    """The dofs of a scalar P2 basis in the node order of MeshTet2: vertices, then edges."""
    return np.concatenate([basis.nodal_dofs[0], basis.edge_dofs[0]])


def _match(now, before, x):
    """The dof of ``now`` for each dof of ``before``: the same mesh, moved."""
    out = np.empty(before.N, dtype=int)
    out[_p2_order(before)] = _p2_order(now)
    return out


def _mul(a, b):
    return np.einsum("ij...,jk...->ik...", a, b)


def _identity(F):
    return np.broadcast_to(np.eye(3).reshape(3, 3, *(1,)*(F.ndim - 2)), F.shape)


def _eye(w):
    return np.eye(3).reshape(3, 3, 1, 1)
