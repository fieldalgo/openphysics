# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent modal solve for the CAD natural frequency corpus (cad_modes_cases.json), with scikit-fem.

``same_mesh_modes`` solves K u = (2 pi f)^2 M u on a given tetrahedral mesh with straight-edged ten-node
elements (scikit-fem's ElementTetP2 on the four-node mesh), as contract version 17 section 3 states: linear
isotropic elasticity, the consistent mass, no damping. The stiffness is integrated with an order 2 rule and
the mass with an order 4 rule, both exact on straight elements. Held faces are given as boundary triangles;
every degree of freedom on them (vertices and edge midpoints) is held in the named components. It imports
nothing of the solvers it checks. scikit-fem is imported inside the functions, so this module loads
without it (tools/check_reference_zones.py). Units are SI."""
import numpy as np


def _per_element(basis, values):
    return np.repeat(np.asarray(values, dtype=float)[:, None], basis.X.shape[-1], axis=1)


def matrices(nodes, tets, young, poisson, density):
    """The P2 stiffness and consistent mass of a tetrahedral mesh (nodes (N, 3) m, tets (M, 4)); the
    material values are per tetrahedron or one number. Returns (basis, K, M)."""
    from skfem import Basis, BilinearForm, ElementTetP2, ElementVector, MeshTet, asm
    from skfem.helpers import ddot, dot, sym_grad, trace

    mesh = MeshTet(np.ascontiguousarray(np.asarray(nodes, float).T), np.ascontiguousarray(np.asarray(tets, np.int64).T))
    m = len(tets)
    young, poisson, density = (np.broadcast_to(np.asarray(v, float), (m,)) for v in (young, poisson, density))
    lam = young * poisson / ((1 + poisson) * (1 - 2 * poisson))
    mu = young / (2 * (1 + poisson))
    stiff_basis = Basis(mesh, ElementVector(ElementTetP2()), intorder=2)
    mass_basis = Basis(mesh, ElementVector(ElementTetP2()), intorder=4)

    @BilinearForm
    def elasticity(u, v, w):
        e_u, e_v = sym_grad(u), sym_grad(v)
        return 2 * w["mu"] * ddot(e_u, e_v) + w["lam"] * trace(e_u) * trace(e_v)

    @BilinearForm
    def mass(u, v, w):
        return w["rho"] * dot(u, v)

    k = asm(elasticity, stiff_basis, lam=_per_element(stiff_basis, lam), mu=_per_element(stiff_basis, mu))
    mm = asm(mass, mass_basis, rho=_per_element(mass_basis, density))
    return stiff_basis, k, mm


def held_dofs(basis, held):
    """The held degrees of freedom: ``held`` is a list of (triangles (T, 3) node indices, components), the
    components a subset of (0, 1, 2)."""
    mesh = basis.mesh
    facets = {tuple(sorted(f)): i for i, f in enumerate(mesh.facets.T)}
    out = []
    for triangles, components in held:
        idx = np.array([facets[tuple(sorted(t))] for t in np.asarray(triangles)], dtype=np.int64)
        dofs = basis.get_dofs(facets=idx)
        for c in components:
            out.append(dofs.all(f"u^{c + 1}"))
    return np.unique(np.concatenate(out)) if out else np.zeros(0, np.int64)


def unit_motions(basis):
    """The three vectors moving every node by one along x, y and z (the e of section 4). Every degree of
    freedom of a Lagrange P2 element is a nodal value (vertex or edge midpoint), so each component's are 1."""
    out = []
    for indices in basis.split_indices():
        e = np.zeros(basis.N)
        e[indices] = 1.0
        out.append(e)
    return out


def same_mesh_modes(nodes, tets, young, poisson, density, held, count):
    """The lowest ``count`` modes: a list of dicts with ``frequency_hz`` and ``effective_mass_kg`` [x, y, z]
    ((phi^T M e)^2 / (phi^T M phi), e moving every node, held ones included), and the mesh's mass."""
    from scipy.sparse.linalg import eigsh
    from skfem import condense

    basis, k, m = matrices(nodes, tets, young, poisson, density)
    d = held_dofs(basis, held)
    kc, mc, _, interior = condense(k, m, D=d)
    # a fixed start vector, so that two runs on one machine repeat bit for bit (ARPACK starts at random otherwise)
    start = np.linspace(1.0, 2.0, kc.shape[0])
    values, vectors = eigsh(kc, k=count, M=mc, sigma=0, which="LM", v0=start)
    order = np.argsort(values)
    motions = unit_motions(basis)
    total = float(motions[0] @ (m @ motions[0]))
    modes = []
    for j in order:
        phi = np.zeros(k.shape[0])
        phi[interior] = vectors[:, j]
        norm = float(phi @ (m @ phi))
        modes.append({"frequency_hz": float(np.sqrt(values[j]) / (2 * np.pi)),
                      "effective_mass_kg": [float((phi @ (m @ e)) ** 2 / norm) for e in motions]})
    return modes, total


def box_mesh(lengths, divisions):
    """A structured tetrahedral mesh of the box [0, lengths] (m), scikit-fem's own split of each cell."""
    from skfem import MeshTet

    mesh = MeshTet.init_tensor(*(np.linspace(0.0, length, n + 1) for length, n in zip(lengths, divisions)))
    return mesh.p.T.copy(), mesh.t.T.copy()


def boundary_triangles_on(nodes, tets, axis, value, tol=1e-12):
    """The boundary triangles of the mesh lying on the plane x_axis = value."""
    faces = {}
    for t in np.asarray(tets):
        for f in ((t[0], t[1], t[2]), (t[0], t[1], t[3]), (t[0], t[2], t[3]), (t[1], t[2], t[3])):
            key = tuple(sorted(f))
            faces[key] = faces.get(key, 0) + 1
    out = [f for f, n in faces.items() if n == 1 and np.all(np.abs(nodes[list(f), axis] - value) < tol)]
    return np.array(out, dtype=np.int64)
