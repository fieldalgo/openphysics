# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent linear buckling solve for the CAD buckling corpus (cad_buckling_cases.json), with scikit-fem, and the
closed forms and the one-dimensional column the corpus compares with.

``same_mesh_buckling`` solves the prestress K u0 = f of the study's loads on a given tetrahedral mesh with straight
ten-node elements (scikit-fem's ElementTetP2 on the four-node mesh), then the lowest positive load factors of
(K + lambda K_sigma(sigma0)) phi = 0 with every held component held at zero: linear isotropic elasticity, the stiffness
integrated with an order 2 rule and the geometric stiffness K_sigma with an order 4 rule (both exact on straight
elements: the prestress is linear and the shape gradients linear on a ten-node tetrahedron, so its integrand is cubic).
Loads: a pressure on boundary triangles, a force spread uniformly over its triangles' area (as version 11 section 8
spreads it) and a weight rho a. The factors are found as the largest mu = 1 / lambda of (-K_sigma) phi = mu K phi, K
symmetric positive definite once held, by ARPACK from a fixed start vector. It imports nothing of the solvers it checks.
scikit-fem is imported inside the functions, so this module loads without it. Units are SI.

``column_factor`` is a one-dimensional Euler-Bernoulli column (cubic Hermite elements, exact for a uniform column), a
bending stiffness and an axial force that may vary along it: a stepped column of two materials and a column under its
weight and a top load, converged by refinement (``python tests/simcase/cad_buckling_reference.py`` prints its
convergence)."""
import math

import numpy as np

GREENHILL = 7.837347   # q L^3 / (E I) at which a column fixed at its foot buckles under its own weight alone


def _per_element(basis, values):
    return np.repeat(np.asarray(values, dtype=float)[:, None], basis.X.shape[-1], axis=1)


def _facet_index(mesh, triangles):
    facets = {tuple(sorted(f)): i for i, f in enumerate(mesh.facets.T)}
    return np.array([facets[tuple(sorted(t))] for t in np.asarray(triangles)], dtype=np.int64)


def same_mesh_buckling(nodes, tets, young, poisson, held, count, pressures=(), forces=(), density=None,
                       acceleration=None, start=None):
    """The lowest ``count`` positive load factors and their shapes.

    nodes (N, 3) m and tets (M, 4) four-node tetrahedra; young, poisson (and density) per tetrahedron or one number;
    held: a list of (triangles (T, 3) node indices, components) held at zero; pressures: a list of (triangles, pascals),
    a pressure pushing into the body; forces: a list of (triangles, (fx, fy, fz) newtons) spread over their area;
    acceleration (3,) m/s2 with density: the weight. Returns a dict: ``factors`` (rising), ``shapes`` (count, N, 3) at
    the mesh's vertices, each scaled so that its largest vertex displacement is 1, ``prestress_max_m`` (the largest
    vertex displacement of the prestress), ``von_mises_pa`` per tetrahedron at its centroid and ``basis``."""
    import skfem as fem
    from scipy.sparse.linalg import LinearOperator, eigsh, splu
    from skfem import Basis, BilinearForm, ElementTetP2, ElementVector
    from skfem.helpers import ddot, dot, grad, sym_grad, trace

    mesh = fem.MeshTet(np.ascontiguousarray(np.asarray(nodes, float).T),
                       np.ascontiguousarray(np.asarray(tets, np.int64).T))
    m = len(tets)
    young, poisson = (np.broadcast_to(np.asarray(v, float), (m,)) for v in (young, poisson))
    lam = young * poisson / ((1 + poisson) * (1 - 2 * poisson))
    mu = young / (2 * (1 + poisson))
    element = ElementVector(ElementTetP2())
    basis = Basis(mesh, element, intorder=2)
    basis4 = Basis(mesh, element, intorder=4)

    @BilinearForm
    def elasticity(u, v, w):
        e_u, e_v = sym_grad(u), sym_grad(v)
        return 2 * w["mu"] * ddot(e_u, e_v) + w["lam"] * trace(e_u) * trace(e_v)

    k = fem.asm(elasticity, basis, lam=_per_element(basis, lam), mu=_per_element(basis, mu))
    f = np.zeros(basis.N)
    for triangles, pa in pressures:
        fb = fem.FacetBasis(mesh, element, facets=_facet_index(mesh, triangles), intorder=4)

        @fem.LinearForm
        def push(v, w, pa=pa):
            return -pa * dot(w.n, v)
        f += fem.asm(push, fb)
    for triangles, force in forces:
        fb = fem.FacetBasis(mesh, element, facets=_facet_index(mesh, triangles), intorder=4)
        p = np.asarray(nodes, float)[np.asarray(triangles)]
        area = float(0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1).sum())
        traction = np.asarray(force, float) / area

        @fem.LinearForm
        def pull(v, w, t=traction):
            return t[0] * v[0] + t[1] * v[1] + t[2] * v[2]
        f += fem.asm(pull, fb)
    if acceleration is not None:
        rho = np.broadcast_to(np.asarray(density, float), (m,))
        a = np.asarray(acceleration, float)

        @fem.LinearForm
        def weight(v, w):
            return w["rho"] * (a[0] * v[0] + a[1] * v[1] + a[2] * v[2])
        f += fem.asm(weight, basis4, rho=_per_element(basis4, rho))
    held_dofs = []
    for triangles, components in held:
        dofs = basis.get_dofs(facets=_facet_index(mesh, triangles))
        held_dofs += [dofs.all(f"u^{c + 1}") for c in components]
    d = np.unique(np.concatenate(held_dofs)) if held_dofs else np.zeros(0, np.int64)
    interior = np.setdiff1d(np.arange(basis.N), d)
    u0 = np.zeros(basis.N)
    kii = k[interior][:, interior].tocsc()
    lu = splu(kii)
    u0[interior] = lu.solve(f[interior])
    # the prestress at the order 4 points: sigma = 2 mu eps + lam tr(eps) I
    u4 = basis4.interpolate(u0)
    eps = sym_grad(u4)
    lam4, mu4 = _per_element(basis4, lam), _per_element(basis4, mu)
    tr = eps[0, 0] + eps[1, 1] + eps[2, 2]
    sigma = 2 * mu4 * eps + lam4 * tr * np.eye(3)[:, :, None, None]

    @BilinearForm
    def geometric(u, v, w):
        gu, gv = grad(u), grad(v)
        return np.einsum("ki...,ij...,kj...->...", gu, w["s"], gv)

    ks = fem.asm(geometric, basis4, s=sigma)
    sii = (-ks)[interior][:, interior].tocsc()
    # fixed start vector: two runs on one machine repeat bit for bit
    v0 = np.linspace(1.0, 2.0, len(interior)) if start is None else start
    minv = LinearOperator(kii.shape, matvec=lu.solve, dtype=float)
    want = min(count + 6, len(interior) - 1)
    # at most 500 restarts: loads that only pull leave no positive 1 / factor to converge to, and ARPACK raises
    # ArpackNoConvergence then instead of running on
    values, vectors = eigsh(sii, k=want, M=kii, Minv=minv, which="LA", v0=v0, tol=1e-12, maxiter=500)
    keep = [j for j in np.argsort(-values) if values[j] > 0][:count]
    factors = [float(1 / values[j]) for j in keep]
    vertex = basis.nodal_dofs          # (3, N_vertices): the vertex dofs of each component
    shapes = []
    for j in keep:
        phi = np.zeros(basis.N)
        phi[interior] = vectors[:, j]
        s = np.stack([phi[vertex[c]] for c in range(3)], axis=1)
        s /= np.linalg.norm(s, axis=1).max()
        shapes.append(s)
    u_vertex = np.stack([u0[vertex[c]] for c in range(3)], axis=1)
    # von Mises at each tetrahedron's centroid from the prestress
    basis_c = Basis(mesh, element, intorder=1)
    e_c = sym_grad(basis_c.interpolate(u0))
    tr_c = e_c[0, 0] + e_c[1, 1] + e_c[2, 2]
    s_c = 2 * mu[:, None] * e_c + lam[:, None] * tr_c * np.eye(3)[:, :, None, None]
    s_c = s_c[..., 0]
    dev = s_c - np.trace(s_c)[None, None] / 3 * np.eye(3)[:, :, None]
    vm = np.sqrt(1.5 * np.einsum("ij...,ij...->...", dev, dev))
    return {"factors": factors, "shapes": np.array(shapes),
            "prestress_max_m": float(np.linalg.norm(u_vertex, axis=1).max()), "von_mises_pa": vm, "basis": basis}


def principal_angles(a, b):
    """The largest principal angle (radians) between the spans of the columns of a and b (each (n, k))."""
    qa, _ = np.linalg.qr(a)
    qb, _ = np.linalg.qr(b)
    s = np.linalg.svd(qa.T @ qb, compute_uv=False)
    return float(np.arccos(np.clip(s.min(), -1.0, 1.0)))


# closed forms

def shear_coefficient_rectangle(poisson):
    """Cowper's shear coefficient of a rectangle."""
    return 10 * (1 + poisson) / (12 + 11 * poisson)


def shear_coefficient_thin_tube(poisson):
    """Cowper's shear coefficient of a thin-walled circular tube."""
    return 2 * (1 + poisson) / (4 + 3 * poisson)


def euler_shear(young, poisson, inertia, area, length, effective, kappa):
    """Euler's load pi^2 E I / (K L)^2 with Timoshenko's shear correction P / (1 + P / (kappa G A)), in newtons."""
    p = math.pi ** 2 * young * inertia / (effective * length) ** 2
    g = young / (2 * (1 + poisson))
    return p / (1 + p / (kappa * g * area))


# the one-dimensional column

def column_factor(segments, top_force, weight_per_length=None, n=100, count=1):
    """The lowest load factors of a column fixed at x = 0 and free at its top: ``segments`` a list of (length m, E I
    N m2), foot first; ``top_force`` the compressive force at the top (N); ``weight_per_length`` a list, one a segment,
    of the weight per metre (N/m) pressing down, or None. Every load grows with the factor. Euler-Bernoulli, Hermite
    elements, ``n`` in all (spread over the segments by length), the geometric stiffness exact for an axial force
    linear in each element."""
    from scipy.linalg import eigh
    total = sum(length for length, _ in segments)
    xs, eis, qs = [0.0], [], []
    for s, (length, ei) in enumerate(segments):
        m = max(1, round(n * length / total))
        x0 = xs[-1]
        xs += list(x0 + np.linspace(0, length, m + 1)[1:])
        eis += [ei] * m
        qs += [0.0 if weight_per_length is None else weight_per_length[s]] * m
    xs = np.array(xs)
    ne = len(xs) - 1
    # the axial force (compression positive) at each node: the top force plus the weight above
    nforce = np.zeros(len(xs))
    nforce[-1] = top_force
    for e in range(ne - 1, -1, -1):
        nforce[e] = nforce[e + 1] + qs[e] * (xs[e + 1] - xs[e])
    size = 2 * len(xs)
    kmat = np.zeros((size, size))
    gmat = np.zeros((size, size))
    gauss, weights = np.polynomial.legendre.leggauss(4)
    for e in range(ne):
        h = xs[e + 1] - xs[e]
        dofs = [2 * e, 2 * e + 1, 2 * e + 2, 2 * e + 3]
        ke = eis[e] / h ** 3 * np.array([[12, 6 * h, -12, 6 * h], [6 * h, 4 * h * h, -6 * h, 2 * h * h],
                                          [-12, -6 * h, 12, -6 * h], [6 * h, 2 * h * h, -6 * h, 4 * h * h]])
        ge = np.zeros((4, 4))
        for s, w in zip(gauss, weights):
            xi = (s + 1) / 2
            dn = np.array([(-6 * xi + 6 * xi * xi) / h, 1 - 4 * xi + 3 * xi * xi, (6 * xi - 6 * xi * xi) / h,
                           -2 * xi + 3 * xi * xi])
            force = nforce[e] * (1 - xi) + nforce[e + 1] * xi
            ge += force * np.outer(dn, dn) * w * h / 2
        kmat[np.ix_(dofs, dofs)] += ke
        gmat[np.ix_(dofs, dofs)] += ge
    free = np.arange(2, size)
    values = eigh(gmat[np.ix_(free, free)], kmat[np.ix_(free, free)], eigvals_only=True)
    mus = np.sort(values[values > 0])[::-1]
    return [float(1 / x) for x in mus[:count]]


def main():
    e, a, length = 200e9, 0.01, 0.2
    ei = e * a ** 4 / 12
    print("uniform fixed-free: exact pi^2 E I / (4 L^2) =", math.pi ** 2 * ei / (4 * length ** 2))
    for n in (25, 50, 100):
        print(n, column_factor([(length, ei)], 1.0, n=n))
    print("Greenhill: q L^3 / E I =", GREENHILL)
    for n in (25, 50, 100):
        lam = column_factor([(length, ei)], 0.0, [1.0], n=n)[0]
        print(n, lam * length ** 3 / ei)


if __name__ == "__main__":
    main()
