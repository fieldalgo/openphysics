# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Materials, meshes, closed forms and error norms for the galerkin.piezoelectric3d tests (fixed before results).

Materials: the PZT-4-type inputs of piezoelectric_cases (poled along material axis 3) and PZT-5H from its
strain-charge datasheet form (converted by refsol.strain_charge_to_e_form). "Rotated PZT-4" is PZT-4 rotated
by R, the rotation about the axis (1, 2, 3)/sqrt(14) by 0.9 rad: the Voigt constants go to full tensors
C_ijkl, e_kij, eps_ij, are rotated as tensors and come back to Voigt, so every entry is nonzero. The closed
forms below use the full tensors (index form), not the engine's Voigt matrices.
"""
import hashlib

import numpy as np
from scipy.constants import epsilon_0

import piezoelectric_cases as pc
from galerkin.mesh3d import Mesh3D, box_mesh, tag_faces_by_node_sets
from galerkin.quadratic_mesh3d import QuadraticMesh3D, TET10_EDGES
from refsol.piezoelectric import strain_charge_to_e_form

VOIGT = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
DENSITY = 7500.0


# -- materials --------------------------------------------------------------------------------------------------

def pzt4():
    return pc.stiffness(), pc.piezo(), pc.permittivity()


def pzt5h():
    s11, s12, s13, s33, s44 = 16.5e-12, -4.78e-12, -8.45e-12, 20.7e-12, 43.5e-12
    s = np.zeros((6, 6))
    s[0, 0] = s[1, 1] = s11
    s[2, 2] = s33
    s[0, 1] = s[1, 0] = s12
    s[0, 2] = s[2, 0] = s[1, 2] = s[2, 1] = s13
    s[3, 3] = s[4, 4] = s44
    s[5, 5] = 2 * (s11 - s12)
    d = np.zeros((3, 6))
    d[2, 0] = d[2, 1] = -274e-12
    d[2, 2] = 593e-12
    d[0, 4] = d[1, 3] = 741e-12
    m = strain_charge_to_e_form(elastic_compliance=s, piezoelectric_strain_coefficient=d,
                                relative_permittivity=np.diag([3130.0, 3130.0, 3400.0]))
    return np.asarray(m.elasticity_tensor), np.asarray(m.piezoelectric_stress_coefficient), \
        np.asarray(m.relative_permittivity)


def to_tensors(c, e, k):
    """Voigt (engineering shear) -> C_ijkl (Pa), e_kij (C/m^2), eps_ij (F/m)."""
    C = np.zeros((3, 3, 3, 3))
    E = np.zeros((3, 3, 3))
    for a, (i, j) in enumerate(VOIGT):
        for b, (p, q) in enumerate(VOIGT):
            for ii, jj in {(i, j), (j, i)}:
                for pp, qq in {(p, q), (q, p)}:
                    C[ii, jj, pp, qq] = c[a, b]
        for kk in range(3):
            for ii, jj in {(i, j), (j, i)}:
                E[kk, ii, jj] = e[kk, a]
    return C, E, epsilon_0 * np.asarray(k, dtype=float)


def to_voigt(C, E, P):
    """Full tensors -> Voigt c (6, 6), e (3, 6), relative permittivity (3, 3)."""
    c = np.array([[C[i, j, p, q] for (p, q) in VOIGT] for (i, j) in VOIGT])
    e = np.array([[E[k, i, j] for (i, j) in VOIGT] for k in range(3)])
    return 0.5 * (c + c.T), e, 0.5 * (P + P.T) / epsilon_0


def rotation():
    axis = np.array([1.0, 2.0, 3.0]) / np.sqrt(14.0)
    kx = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(0.9) * kx + (1 - np.cos(0.9)) * kx @ kx


def rotate(C, E, P, R):
    return (np.einsum("ia,jb,kc,ld,abcd->ijkl", R, R, R, R, C), np.einsum("ka,ib,jc,abc->kij", R, R, R, E),
            R @ P @ R.T)


def rotated_pzt4():
    """(c, e, k) Voigt of rotated PZT-4 and its tensors (C, E, P)."""
    tensors = rotate(*to_tensors(*pzt4()), rotation())
    return to_voigt(*tensors), tensors


def material(voigt):
    c, e, k = voigt
    return dict(elasticity_tensor=c, piezoelectric_stress_coefficient=e, relative_permittivity=k)


# -- closed forms (index form) ----------------------------------------------------------------------------------

def stress_flux(C, E, P, grad_u, grad_phi):
    """sigma_ij = C_ijkl du_k/dx_l + e_kij dphi/dx_k, D_i = e_ikl du_k/dx_l - eps_ik dphi/dx_k (..., 3, 3), (..., 3)."""
    sigma = np.einsum("ijkl,...kl->...ij", C, grad_u) + np.einsum("kij,...k->...ij", E, grad_phi)
    flux = np.einsum("ikl,...kl->...i", E, grad_u) - np.einsum("ik,...k->...i", P, grad_phi)
    return sigma, flux


def voigt_strain(grad_u):
    g = grad_u
    return np.stack([g[..., 0, 0], g[..., 1, 1], g[..., 2, 2], g[..., 1, 2] + g[..., 2, 1],
                     g[..., 0, 2] + g[..., 2, 0], g[..., 0, 1] + g[..., 1, 0]], axis=-1)


def voigt_stress(sigma):
    return np.stack([sigma[..., i, j] for (i, j) in VOIGT], axis=-1)


class Quadratic:
    """u_i = a_i + B_ij x_j + 1/2 H_ijk x_j x_k, phi = p + q.x + 1/2 x.R.x (H_ijk = H_ikj, R symmetric); with
    H = R = 0 the uniform fields. Body force and free charge are constants: f_i = -(C_ijkl H_klj + e_kij R_kj),
    rho = e_ikl H_kli - eps_ik R_ki."""

    def __init__(self, tensors, a, B, H, p, q, R):
        self.C, self.E, self.P = tensors
        self.a, self.B, self.H = np.asarray(a, float), np.asarray(B, float), np.asarray(H, float)
        self.p, self.q, self.R = float(p), np.asarray(q, float), np.asarray(R, float)

    def u(self, x):
        return self.a + x @ self.B.T + 0.5 * np.einsum("ijk,...j,...k->...i", self.H, x, x)

    def phi(self, x):
        return self.p + x @ self.q + 0.5 * np.einsum("jk,...j,...k->...", self.R, x, x)

    def grad_u(self, x):
        return self.B + np.einsum("ijk,...k->...ij", self.H, x)

    def grad_phi(self, x):
        return self.q + x @ self.R.T

    def fields(self, x):
        return stress_flux(self.C, self.E, self.P, self.grad_u(x), self.grad_phi(x))

    def body_force(self):
        return -(np.einsum("ijkl,klj->i", self.C, self.H) + np.einsum("kij,kj->i", self.E, self.R))

    def free_charge(self):
        return float(np.einsum("ikl,kli->", self.E, self.H) - np.einsum("ik,ki->", self.P, self.R))


def uniform(tensors):
    B = np.array([[1.0, 0.3, -0.2], [0.5, -0.7, 0.1], [0.2, 0.4, 0.9]]) * 1e-4
    return Quadratic(tensors, [1e-7, -2e-7, 3e-7], B, np.zeros((3, 3, 3)), 5.0, [-1e5, 2e5, -3e5], np.zeros((3, 3)))


def quadratic(tensors):
    rng = np.random.default_rng(20261215)
    H = rng.uniform(-1, 1, (3, 3, 3)) * 0.2
    H = 0.5 * (H + H.transpose(0, 2, 1))
    R = rng.uniform(-1, 1, (3, 3)) * 1e8
    R = 0.5 * (R + R.T)
    base = uniform(tensors)
    return Quadratic(tensors, base.a, base.B, H, base.p, base.q, R)


class Manufactured:
    """u_i = U0 sin(k_i.x + a_i), phi = PHI0 sin(k_phi.x + b) on the cube [0, L]^3 (L = 1 mm)."""
    L, U0, PHI0 = 1e-3, 1e-7, 10.0

    def __init__(self, tensors):
        self.C, self.E, self.P = tensors
        k = np.pi / self.L
        self.k = k * np.array([[1.0, 0.6, 0.3], [0.4, 1.1, -0.5], [-0.7, 0.2, 0.9]])
        self.a = np.array([0.3, 0.5, -0.4])
        self.kp = k * np.array([0.8, -0.6, 1.2])
        self.b = 0.7

    def u(self, x):
        return self.U0 * np.sin(x @ self.k.T + self.a)

    def phi(self, x):
        return self.PHI0 * np.sin(x @ self.kp + self.b)

    def grad_u(self, x):
        return self.U0 * np.cos(x @ self.k.T + self.a)[..., :, None] * self.k

    def grad_phi(self, x):
        return self.PHI0 * np.cos(x @ self.kp + self.b)[..., None] * self.kp

    def fields(self, x):
        return stress_flux(self.C, self.E, self.P, self.grad_u(x), self.grad_phi(x))

    def body_force(self, x):
        hess_u = -self.U0 * np.sin(x @ self.k.T + self.a)[..., :, None, None] * self.k[:, :, None] * self.k[:, None, :]
        hess_p = -self.PHI0 * np.sin(x @ self.kp + self.b)[..., None, None] * np.outer(self.kp, self.kp)
        div = np.einsum("ijkl,...klj->...i", self.C, hess_u) + np.einsum("kij,...kj->...i", self.E, hess_p)
        return -div

    def free_charge(self, x):
        hess_u = -self.U0 * np.sin(x @ self.k.T + self.a)[..., :, None, None] * self.k[:, :, None] * self.k[:, None, :]
        hess_p = -self.PHI0 * np.sin(x @ self.kp + self.b)[..., None, None] * np.outer(self.kp, self.kp)
        return np.einsum("ikl,...kli->...", self.E, hess_u) - np.einsum("ik,...ki->...", self.P, hess_p)


def xyz(f):
    """Wrap a function of points (..., 3) as a callback (x, y, z)."""
    return lambda x, y, z: f(np.stack(np.broadcast_arrays(x, y, z), axis=-1))


# -- faces and normals -------------------------------------------------------------------------------------------

NORMALS = {"x0": (-1, 0, 0), "x1": (1, 0, 0), "y0": (0, -1, 0), "y1": (0, 1, 0), "z0": (0, 0, -1), "z1": (0, 0, 1)}


def traction(fields, tag):
    n = np.array(NORMALS[tag], dtype=float)
    return lambda x, y, z: np.einsum("...ij,j->...i", fields(np.stack(np.broadcast_arrays(x, y, z), -1))[0], n)


def surface_charge(fields, tag):
    n = np.array(NORMALS[tag], dtype=float)
    return lambda x, y, z: -fields(np.stack(np.broadcast_arrays(x, y, z), -1))[1] @ n


# -- meshes -----------------------------------------------------------------------------------------------------

def retag(mesh, node_sets):
    """A copy of ``mesh`` with exterior faces tagged by the given node sets."""
    out = Mesh3D(mesh.nodes, mesh.tets, regions=mesh.regions, region_names=mesh.region_names)
    out.tagged_faces = tag_faces_by_node_sets(out, node_sets)
    out.boundary = {k: np.unique(v) for k, v in out.tagged_faces.items()}
    return out


def s4_mesh():
    """2 x 2 x 1 mm, 4 x 4 x 2 cells; the top split into drive (x <= 0.75 mm), gap and float (x >= 1.25 mm)."""
    mesh = box_mesh(2e-3, 2e-3, 1e-3, 4, 4, 2)
    return _split_top(mesh, 0.75e-3, 1.25e-3, 1e-3)


def s7_mesh():
    """The S7/M4 case: 3 x 2 x 1 mm, 6 x 4 x 2 cells, regions lower (centroid z < 0.5 mm) and upper; the top split
    into drive (x <= 1 mm), gap and float (x >= 1.5 mm)."""
    mesh = box_mesh(3e-3, 2e-3, 1e-3, 6, 4, 2)
    lower = mesh.nodes[mesh.tets].mean(axis=1)[:, 2] < 0.5e-3
    mesh = Mesh3D(mesh.nodes, mesh.tets, regions=np.where(lower, 0, 1), region_names=["lower", "upper"])
    return _split_top(mesh, 1e-3, 1.5e-3, 1e-3)


def _split_top(mesh, a, b, lz):
    x, y, z = mesh.nodes.T
    lx, ly = x.max(), y.max()
    tol = 1e-12
    faces = mesh.outward_boundary_faces()
    p = mesh.nodes[faces]                                    # (F, 3, 3)
    groups = {}
    on = lambda axis, v: np.all(np.abs(p[:, :, axis] - v) < tol, axis=1)   # noqa: E731
    top = on(2, lz)
    groups["drive"] = top & np.all(p[:, :, 0] <= a + tol, axis=1)
    groups["float"] = top & np.all(p[:, :, 0] >= b - tol, axis=1)
    groups["gap"] = top & ~groups["drive"] & ~groups["float"]
    groups["z0"] = on(2, 0.0)
    rest = ~(top | groups["z0"])
    for tag, axis, v in (("x0", 0, 0.0), ("x1", 0, lx), ("y0", 1, 0.0), ("y1", 1, ly)):
        groups[tag] = rest & on(axis, v)
    claimed = sum(g.astype(int) for g in groups.values())
    assert np.all(claimed == 1)
    out = Mesh3D(mesh.nodes, mesh.tets, regions=mesh.regions, region_names=mesh.region_names)
    out.tagged_faces = {k: faces[g] for k, g in groups.items()}
    out.boundary = {k: np.unique(v) for k, v in out.tagged_faces.items()}
    return out


def canonical_sha256(mesh):
    keyed = np.array([sorted(map(tuple, t)) for t in mesh.nodes[mesh.tets]], dtype=float).reshape(-1, 12)
    keyed = keyed[np.lexsort(keyed.T[::-1])]
    return hashlib.sha256(np.ascontiguousarray(keyed, "<f8").tobytes()).hexdigest()


ROLLERS = {"x0": (0.0, None, None), "x1": (0.0, None, None), "y0": (None, 0.0, None), "y1": (None, 0.0, None)}


# -- error norms ------------------------------------------------------------------------------------------------

def _tet_rule(n):
    g, w = np.polynomial.legendre.leggauss(n)
    g, w = (g + 1) / 2, w / 2
    u, v, t = np.meshgrid(g, g, g, indexing="ij")
    wu, wv, wt = np.meshgrid(w, w, w, indexing="ij")
    x, y, z = u.ravel(), (v * (1 - u)).ravel(), (t * (1 - u) * (1 - v)).ravel()
    weight = (wu * wv * wt * (1 - u) ** 2 * (1 - v)).ravel() * 6
    return np.column_stack([1 - x - y - z, x, y, z]), weight


def _basis(bary, order):
    if order == 1:
        return bary, np.broadcast_to(np.eye(4), (len(bary), 4, 4))
    s, e = TET10_EDGES.T
    values = np.column_stack((bary * (2 * bary - 1), 4 * bary[:, s] * bary[:, e]))
    deriv = np.zeros((len(bary), 10, 4))
    deriv[:, np.arange(4), np.arange(4)] = 4 * bary - 1
    deriv[:, np.arange(4, 10), s] = 4 * bary[:, e]
    deriv[:, np.arange(4, 10), e] += 4 * bary[:, s]
    return values, deriv


def errors(mesh, result, exact):
    """(L2 u, H1-seminorm u, L2 phi, H1-seminorm phi) of the result against ``exact`` (u, grad_u, phi, grad_phi
    callables on points), with a degree-9 collapsed Gauss rule on every tetrahedron."""
    order = result.element_order
    cells = QuadraticMesh3D(mesh).tets if order == 2 else mesh.tets
    p = mesh.nodes[mesh.tets]                                                    # (T, 4, 3)
    edges = p[:, 1:] - p[:, :1]
    inv = np.linalg.inv(edges)                                                   # (T, 3, 3)
    grad_bary = np.zeros((len(p), 4, 3))
    grad_bary[:, 1:] = np.transpose(inv, (0, 2, 1))
    grad_bary[:, 0] = -grad_bary[:, 1:].sum(axis=1)
    volume = np.abs(np.linalg.det(edges)) / 6
    bary, w = _tet_rule(6)
    values, deriv = _basis(bary, order)
    points = np.einsum("qa,tad->tqd", bary, p)
    grads = np.einsum("qkb,tbd->tqkd", deriv, grad_bary)
    u = result.displacement[cells]                                               # (T, k, 3)
    phi = result.electric_potential[cells]
    uh = np.einsum("qk,tki->tqi", values, u)
    guh = np.einsum("tqkj,tki->tqij", grads, u)
    ph = np.einsum("qk,tk->tq", values, phi)
    gph = np.einsum("tqkj,tk->tqj", grads, phi)
    weight = volume[:, None] * w[None, :]
    norm = lambda a: float(np.sqrt(np.sum(weight * np.sum(a.reshape(a.shape[0], a.shape[1], -1) ** 2, -1))))  # noqa
    return (norm(uh - exact.u(points)), norm(guh - exact.grad_u(points)), norm(ph - exact.phi(points)),
            norm(gph - exact.grad_phi(points)))
