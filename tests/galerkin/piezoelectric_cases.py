# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Material, meshes and closed forms for the galerkin.piezoelectric tests (fixed before results).

Material: PZT-4-type input constants (their source is not evidence; they are inputs), poled along
material axis 3 = +y. Voigt order 1 = xx, 2 = yy, 3 = zz, 4 = yz, 5 = xz, 6 = xy of the material
axes; the mesh plane (x, y) is the material (1, 3) plane.
"""
import numpy as np
from scipy.constants import epsilon_0

from galerkin.mesh import Mesh

C11, C12, C13, C33, C44, C66 = 139e9, 77.8e9, 74.3e9, 115e9, 25.6e9, 30.6e9
E31, E33, E15 = -5.2, 15.1, 12.7
K11, K33 = 730.0, 635.0                     # relative permittivities eps^S / eps0
EPS11, EPS33 = K11 * epsilon_0, K33 * epsilon_0


def stiffness(c11=C11, c12=C12, c13=C13, c33=C33, c44=C44, c66=C66):
    """Voigt c^E (6, 6) of a 6mm (transversely isotropic about axis 3) material."""
    c = np.zeros((6, 6))
    c[0, 0] = c[1, 1] = c11
    c[2, 2] = c33
    c[0, 1] = c[1, 0] = c12
    c[0, 2] = c[2, 0] = c[1, 2] = c[2, 1] = c13
    c[3, 3] = c[4, 4] = c44
    c[5, 5] = c66
    return c


def piezo(e31=E31, e33=E33, e15=E15):
    """Voigt e (3, 6) of a 6mm material: e31 = e32, e33, e15 = e24."""
    e = np.zeros((3, 6))
    e[2, 0] = e[2, 1] = e31
    e[2, 2] = e33
    e[0, 4] = e[1, 3] = e15
    return e


def permittivity(k11=K11, k33=K33):
    return np.diag([k11, k11, k33])


def reduced():
    """The plane-strain blocks c2 (3, 3), e2 (2, 3), eps2 (2, 2) in F/m, by the registered rule."""
    c, e = stiffness(), piezo()
    idx, fld = [0, 2, 4], [0, 2]
    return c[np.ix_(idx, idx)], e[np.ix_(fld, idx)], epsilon_0 * permittivity()[np.ix_(fld, fld)]


def box_mesh(lx, ly, nx, ny, top_split=None):
    """The comparison grid rule: vertices (i lx/nx, j ly/ny), k = j (nx + 1) + i, cells j outer and i inner,
    (i + j) even split into (a, b, d), (a, d, c), odd into (a, b, c), (b, d, c). Tags left, right, bottom,
    top; with top_split = {tag: range of i}, the top edges are tagged by those ranges instead."""
    xs, ys = np.arange(nx + 1) / nx * lx, np.arange(ny + 1) / ny * ly
    nodes = np.array([[xs[i], ys[j]] for j in range(ny + 1) for i in range(nx + 1)])
    k = lambda i, j: j * (nx + 1) + i                                                  # noqa: E731
    tri = []
    for j in range(ny):
        for i in range(nx):
            a, b, c, d = k(i, j), k(i + 1, j), k(i, j + 1), k(i + 1, j + 1)
            tri += [[a, b, d], [a, d, c]] if (i + j) % 2 == 0 else [[a, b, c], [b, d, c]]
    edges = {"bottom": [[k(i, 0), k(i + 1, 0)] for i in range(nx)],
             "left": [[k(0, j), k(0, j + 1)] for j in range(ny)],
             "right": [[k(nx, j), k(nx, j + 1)] for j in range(ny)]}
    if top_split is None:
        edges["top"] = [[k(i, ny), k(i + 1, ny)] for i in range(nx)]
    else:
        for tag, span in top_split.items():
            edges[tag] = [[k(i, ny), k(i + 1, ny)] for i in span]
    edges = {key: np.array(v, dtype=int).reshape(-1, 2) for key, v in edges.items()}
    return Mesh(nodes, np.array(tri), {key: np.unique(v) for key, v in edges.items()}, edges,
                np.zeros(len(tri), dtype=int), ["piezo"])


def perturbed_mesh(n, seed=0, amount=0.25):
    """Unit square n x n of the grid rule with interior vertices moved by up to amount * h (a patch mesh)."""
    mesh = box_mesh(1.0, 1.0, n, n)
    rng = np.random.default_rng(seed)
    nodes = mesh.nodes.copy()
    inside = (nodes[:, 0] > 0) & (nodes[:, 0] < 1) & (nodes[:, 1] > 0) & (nodes[:, 1] < 1)
    nodes[inside] += amount / n * rng.uniform(-1, 1, (int(inside.sum()), 2))
    return Mesh(nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges, mesh.regions, mesh.region_names)


def material():
    return dict(elasticity_tensor=stiffness(), piezoelectric_stress_coefficient=piezo(),
                relative_permittivity=permittivity())


def dof_points(mesh, edges):
    return np.concatenate([mesh.nodes, 0.5 * (mesh.nodes[edges[:, 0]] + mesh.nodes[edges[:, 1]])])


# -- the manufactured solution (unit square, Dirichlet on the whole boundary) -----------------

U0 = 1e-4                                   # displacement amplitude, m


def potential_scale():
    """s = sqrt(max |c2| / max |eps2|) in V/m: the potential amplitude is s U0."""
    c2, _e2, eps2 = reduced()
    return float(np.sqrt(np.max(np.abs(c2)) / np.max(np.abs(eps2))))


def coupling_squared_max():
    """Largest eigenvalue of c2^-1/2 e2^T eps2^-1 e2 c2^-1/2: the strongest plane-strain coupling k^2."""
    c2, e2, eps2 = reduced()
    w, v = np.linalg.eigh(c2)
    half = v @ np.diag(w ** -0.5) @ v.T
    return float(np.max(np.linalg.eigvalsh(half @ e2.T @ np.linalg.solve(eps2, e2) @ half)))


def _symbols():
    import sympy as s
    x, y = s.symbols("x y")
    P0 = U0 * potential_scale()
    ux = U0 * s.sin(s.pi * x + 0.3) * s.cos(0.8 * s.pi * y)
    uy = U0 * s.cos(0.6 * s.pi * x) * s.sin(s.pi * y + 0.2)
    phi = P0 * s.sin(0.9 * s.pi * x + 0.1) * s.sin(0.7 * s.pi * y + 0.4)
    return s, x, y, ux, uy, phi


def mms():
    """Callables: u (x, y) -> (..., 2), grad u -> (..., 2, 2) [component, derivative], phi, grad phi (..., 2),
    body force f = -div sigma (..., 2) and free charge rho = div D."""
    s, x, y, ux, uy, phi = _symbols()
    c2, e2, eps2 = reduced()
    S = [s.diff(ux, x), s.diff(uy, y), s.diff(ux, y) + s.diff(uy, x)]
    E = [-s.diff(phi, x), -s.diff(phi, y)]
    sig = [sum(c2[a, b] * S[b] for b in range(3)) - sum(e2[b, a] * E[b] for b in range(2)) for a in range(3)]
    D = [sum(e2[a, b] * S[b] for b in range(3)) + sum(eps2[a, b] * E[b] for b in range(2)) for a in range(2)]
    f = [-(s.diff(sig[0], x) + s.diff(sig[2], y)), -(s.diff(sig[2], x) + s.diff(sig[1], y))]
    rho = s.diff(D[0], x) + s.diff(D[1], y)
    lam = lambda expr: s.lambdify((x, y), expr, "numpy")                              # noqa: E731

    def vec(exprs):
        fs = [lam(e) for e in exprs]
        return lambda X, Y: np.stack([np.broadcast_to(fn(X, Y), np.shape(X)) for fn in fs], axis=-1)
    grad_u = [[lam(s.diff(ux, x)), lam(s.diff(ux, y))], [lam(s.diff(uy, x)), lam(s.diff(uy, y))]]
    return dict(
        u=vec([ux, uy]), phi=lambda X, Y: np.broadcast_to(lam(phi)(X, Y), np.shape(X)),
        grad_u=lambda X, Y: np.stack([np.stack([np.broadcast_to(g(X, Y), np.shape(X)) for g in row], -1)
                                      for row in grad_u], -2),
        grad_phi=vec([s.diff(phi, x), s.diff(phi, y)]), f=vec(f), rho=lambda X, Y: np.broadcast_to(lam(rho)(X, Y),
                                                                                                    np.shape(X)))


def error_rule(k=10):
    """A k x k Gauss-Duffy product rule on the unit triangle: barycentric points (k^2, 3), weights summing to 1."""
    g, w = np.polynomial.legendre.leggauss(k)
    g, w = (g + 1) / 2, w / 2
    a, b = np.meshgrid(g, g, indexing="ij")
    wa, wb = np.meshgrid(w, w, indexing="ij")
    xi, eta = (a * (1 - b)).ravel(), b.ravel()
    weight = (2 * wa * wb * (1 - b)).ravel()
    return np.stack([1 - xi - eta, xi, eta], axis=1), weight


def fe_errors(mesh, order, edges, u_dofs, phi_dofs, exact):
    """(L2 u, H1 u, L2 phi, H1 phi) of the discrete fields (dof values (D, 2), (D,)) against the exact ones."""
    from galerkin import _electrostatics_p2 as p2
    bary, weight = error_rule()
    tri = mesh.triangles
    p = mesh.nodes[tri]
    d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    det = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
    inv = np.stack([np.stack([d2[:, 1], -d1[:, 1]], axis=1), np.stack([-d2[:, 0], d1[:, 0]], axis=1)],
                   axis=1) / det[:, None, None]
    grad = np.stack([-inv[:, :, 0] - inv[:, :, 1], inv[:, :, 0], inv[:, :, 1]], axis=1)
    pts = np.einsum("qa,tad->tqd", bary, p)
    w = np.abs(det)[:, None] / 2 * weight[None, :]
    if order == 2:
        space = p2.space(mesh)
        assert np.array_equal(space.edges, edges)
        cells, values, grads = space.cells, p2._basis(bary), p2._basis_gradients(grad, bary)
    else:
        cells, values = tri, bary
        grads = np.broadcast_to(grad[:, None], (len(tri), len(bary), 3, 2))
    X, Y = pts[..., 0], pts[..., 1]
    uh = np.einsum("qi,tic->tqc", values, u_dofs[cells])
    guh = np.einsum("tqid,tic->tqcd", grads, u_dofs[cells])
    ph = np.einsum("qi,ti->tq", values, phi_dofs[cells])
    gph = np.einsum("tqid,ti->tqd", grads, phi_dofs[cells])
    l2u = np.sqrt(np.sum(w * np.sum((uh - exact["u"](X, Y)) ** 2, axis=-1)))
    h1u = np.sqrt(np.sum(w * np.sum((guh - exact["grad_u"](X, Y)) ** 2, axis=(-1, -2))))
    l2p = np.sqrt(np.sum(w * (ph - exact["phi"](X, Y)) ** 2))
    h1p = np.sqrt(np.sum(w * np.sum((gph - exact["grad_phi"](X, Y)) ** 2, axis=-1)))
    return l2u, h1u, l2p, h1p


def interpolation_errors(n, order):
    """fe_errors of the nodal interpolant of the manufactured solution on the n x n unit-square grid."""
    from galerkin import _electrostatics_p2 as p2
    mesh = box_mesh(1.0, 1.0, n, n)
    exact = mms()
    edges = p2.space(mesh).edges if order == 2 else np.zeros((0, 2), dtype=int)
    pts = dof_points(mesh, edges)
    return fe_errors(mesh, order, edges, exact["u"](pts[:, 0], pts[:, 1]), exact["phi"](pts[:, 0], pts[:, 1]), exact)
