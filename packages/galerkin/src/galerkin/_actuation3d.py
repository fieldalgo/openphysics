# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module: the discrete model behind galerkin.electrostatic_actuation3d.

Lengths over one length L of the mesh, stresses over Young's modulus E, the potential over V; the load parameter is
``beta = eps0 V^2 / (E L^2)``. The unknown is the displacement of the solid's ten-node tetrahedra alone:

    R(u) = dU/du - beta eps_r d/du min_phi W(y(u), phi),    W = 1/2 int J |F^-T grad phi|^2,  F = I + grad y,

``U`` the St. Venant-Kirchhoff energy with a given second Piola-Kirchhoff stress added, ``y`` the Laplace extension of the
surface displacement into the gap and ``phi`` the P2 potential on the moved gap. Both gap problems are linear, have one unknown
per node and are factored; so is the solid's stiffness. The tangent of R is exact and is applied, not assembled: its Newton
systems are solved by GMRES preconditioned with the solid's factor, and its lowest eigenvalues relative to the solid's
stiffness without a voltage by Lanczos.
"""
from collections.abc import Mapping
from typing import NamedTuple

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import ArpackNoConvergence, LinearOperator, eigsh, gmres
from .core.solve import splu

from ._public import refuse_text
from ._quadratic_bulk3d import tet10_basis
from .buckling3d import RULE14
from .core.checks import positive_real
from .core.eigen import arpack_rng
from .quadratic_mesh3d import QuadraticMesh3D

#: relative residual of the preconditioned Newton systems; Newton's method repeats until its step is small, so this sets the
#: number of steps and not the error of a state
KRYLOV = 1e-6
KRYLOV_MAX = 80
#: eigenvalues asked for at first; as long as all found are negative, twice as many
EIGENVALUES = 3
_, D14 = tet10_basis(RULE14[0])
_, D_VERTICES = tet10_basis(np.eye(4))
_CHUNK = 4096
_EYE = np.eye(3)


class KrylovStall(RuntimeError):
    """An iteration of the coupled problem that did not reach its tolerance: no state follows from it."""


class Pattern:
    """Sums element matrices of ten nodes into a sparse matrix of blocks, on a pattern found once."""

    def __init__(self, cells, n):
        rows, cols = np.repeat(cells, 10, axis=1).ravel(), np.tile(cells, (1, 10)).ravel()
        keys, where = np.unique(rows.astype(np.int64)*n + cols, return_inverse=True)
        self.n, self.indices = n, keys % n
        self.indptr = np.concatenate([[0], np.cumsum(np.bincount(keys//n, minlength=n))])
        self.sum = sp.csr_matrix((np.ones(len(rows)), (where.reshape(-1), np.arange(len(rows)))), (len(keys), len(rows)))

    def __call__(self, local):
        """(T, 10, 10) or (T, 10, 10, r, c) to a csr matrix (r n, c n), the components of a node together."""
        if local.ndim == 3:
            return sp.csr_matrix((self.sum @ local.reshape(-1), self.indices, self.indptr), (self.n, self.n))
        r, c = local.shape[3:]
        data = (self.sum @ local.reshape(-1, r*c)).reshape(-1, r, c)
        return sp.bsr_matrix((data, self.indices, self.indptr), (r*self.n, c*self.n)).tocsr()


class Block:
    """The tetrahedra of one region: gradients at the 14 points, element vectors and matrices."""

    def __init__(self, points, cells, n):
        self.cells, self.n = cells, n
        x = points[cells[:, :4]]
        edges = x[:, 1:] - x[:, :1]
        self.volume = np.linalg.det(edges)/6
        inverse = np.linalg.inv(edges)                                     # d lambda_{1..3} / dx, columns
        g = np.moveaxis(inverse, 1, 2)
        self.barycentric = np.concatenate([-g.sum(axis=1, keepdims=True), g], axis=1)       # (T, 4, 3)
        self.w = self.volume[:, None]*RULE14[1][None, :]
        self.pattern = Pattern(cells, n)

    def shape_gradients(self, some=slice(None)):
        return np.matmul(D14, self.barycentric[some][:, None])             # (T, Q, 10, 3)

    def gradient(self, values, derivatives=D14):
        """Gradient (T, Q, c, 3) of nodal values (n, c)."""
        local = np.tensordot(values[self.cells], derivatives, axes=([1], [1]))              # (T, c, Q, 4)
        return np.matmul(local.transpose(0, 2, 1, 3), self.barycentric[:, None])

    def vector(self, flux):
        """Nodal (n, c) of int flux_ci d_i N."""
        t, q, c = flux.shape[:3]
        along = np.matmul(flux*self.w[..., None, None], np.swapaxes(self.barycentric, 1, 2)[:, None])        # (T, Q, c, 4)
        local = along.transpose(0, 2, 1, 3).reshape(t*c, 4*q) @ D14.transpose(0, 2, 1).reshape(4*q, 10)
        local = local.reshape(t, c, 10)
        return np.stack([np.bincount(self.cells.ravel(), local[:, k].ravel(), self.n) for k in range(c)], axis=1)

    def sum(self, make, *shape):
        """The matrix of the element matrices make(some) (t, 10, 10, *shape), made in chunks."""
        out = np.empty((len(self.cells), 10, 10, *shape))
        for start in range(0, len(self.cells), _CHUNK):
            some = slice(start, start + _CHUNK)
            out[some] = make(some)
        return self.pattern(out)


def _products(left, right):
    """Sum over the points of left_a right_b: (T, Q, *a) and (T, Q, *b) to (T, *a, *b)."""
    t, q = left.shape[:2]
    a, b = left.shape[2:], right.shape[2:]
    return np.matmul(left.reshape(t, q, -1).transpose(0, 2, 1), right.reshape(t, q, -1)).reshape(t, *a, *b)


def _dot_products(left, right):
    """Sum over the points and the last axis of (T, Q, 10, 3) twice: (T, 10, 10)."""
    t = len(left)
    return np.matmul(left.transpose(0, 2, 1, 3).reshape(t, 10, -1), np.swapaxes(right, 2, 3).reshape(t, -1, 10))


class Gap(NamedTuple):
    """The gap of one solid displacement: its potential and what the exact tangent needs."""
    phi: np.ndarray
    factor: object
    force: np.ndarray           # dW/dy, (n, 3)
    yy: object
    yp: object
    energy: float

    def without_matrices(self):
        return Gap(self.phi, None, self.force, None, None, self.energy)


class Model:
    """The nondimensional equations; ``solid_displacement`` arrays are (n, 3) over all nodes, zero off the solid."""

    def __init__(self, mesh, *, youngs_modulus, poisson_ratio, relative_permittivity, ground, prescribed_displacement,
                 initial_stress, solid_region, gap_region, sliding_boundary):
        if not isinstance(mesh, QuadraticMesh3D):
            raise TypeError("mesh must be a galerkin.QuadraticMesh3D")
        linear = self.linear = mesh.linear_mesh
        names = list(linear.region_names or ())
        for label, name in (("solid_region", solid_region), ("gap_region", gap_region)):
            if name not in names:
                raise ValueError(f"{label} {name!r} is not one of the mesh's region_names {names}")
        if len(names) != 2 or solid_region == gap_region:
            raise ValueError("the mesh must have exactly two regions, the solid and the gap")
        self.mesh = mesh
        for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                            ("relative_permittivity", relative_permittivity)):
            refuse_text(name, value)
        self.E = positive_real(youngs_modulus, "youngs_modulus")
        nu = float(poisson_ratio)
        if not -1.0 < nu < 0.5:
            raise ValueError("poisson_ratio must lie in (-1, 0.5)")
        self.eps_r = positive_real(relative_permittivity, "relative_permittivity")
        self.lam, self.mu = nu/((1 + nu)*(1 - 2*nu)), 0.5/(1 + nu)
        self.S0 = self._stress(initial_stress)
        nodes = np.asarray(mesh.nodes, dtype=float)
        self.L = float(np.max(np.ptp(nodes, axis=0)))
        X = self.points = (nodes - nodes.min(axis=0))/self.L
        n = self.n = len(X)
        in_solid = np.asarray(linear.regions) == names.index(solid_region)
        if not np.any(in_solid) or np.all(in_solid):
            raise ValueError("the mesh needs tetrahedra of both the solid and the gap")
        self.solid, self.field = Block(X, mesh.tets[in_solid], n), Block(X, mesh.tets[~in_solid], n)
        self.solid_nodes, field_nodes = np.unique(self.solid.cells), np.unique(self.field.cells)
        self.surface = np.intersect1d(self.solid_nodes, field_nodes)
        if len(self.surface) < 6:
            raise ValueError("the solid and the gap share no faces")
        walls = self._gap_walls(in_solid)
        self._place(walls, ground, sliding_boundary, field_nodes)
        self._hold(prescribed_displacement, in_solid)
        self._extension()
        self.gap = float(np.min(_distances(X[self.surface], X[self.ground_faces[:, :3]])))
        self.zero = np.zeros((n, 3))
        self.potential_order = self.solid_order = None

    # -- reading

    def _stress(self, given):
        if given is None:
            return np.zeros((3, 3))
        refuse_text("initial_stress", given)
        S = np.asarray(given, dtype=float)
        if S.shape != (3, 3) or not np.all(np.isfinite(S)) or np.max(np.abs(S - S.T)) > 1e-12*np.max(np.abs(S), initial=0):
            raise ValueError("initial_stress must be a finite symmetric 3 x 3 matrix in Pa")
        return 0.5*(S + S.T)/self.E

    def _faces(self, tags, what):
        """{tag: faces of six nodes} of tagged_faces."""
        tags = (tags,) if isinstance(tags, str) else tuple(tags or ())
        for tag in tags:
            if tag not in self.mesh.tagged_faces:
                raise ValueError(f"{what} {tag!r} is not a tag of the mesh's tagged_faces {sorted(self.mesh.tagged_faces)}")
        return {tag: self.mesh.tagged_faces[tag] for tag in tags}

    def _gap_walls(self, in_solid):
        """The gap's exterior faces, six nodes each."""
        faces = self.mesh.lift_faces(self.linear.boundary_faces())
        owner = self._belongs(faces, self.solid.cells)
        return faces[~owner]

    def _belongs(self, faces, cells):
        corners = np.sort(cells[:, :4], axis=1)
        keys = np.concatenate([corners[:, [a, b, c]] for a, b, c in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))])
        return np.isin(_face_keys(np.sort(faces[:, :3], axis=1), self.n), _face_keys(keys, self.n))

    def _place(self, walls, ground, sliding, field_nodes):
        """The potential's unknowns, and per axis the gap's nodes that follow the surface."""
        keys = _face_keys(np.sort(walls[:, :3], axis=1), self.n)
        grounds = self._faces(ground, "ground")
        if not grounds:
            raise ValueError("ground must name at least one tag of the mesh's tagged_faces")
        self.ground_faces = np.concatenate(list(grounds.values()))
        if not np.all(np.isin(_face_keys(np.sort(self.ground_faces[:, :3], axis=1), self.n), keys)):
            raise ValueError("ground must lie on the exterior boundary of the gap")
        slides = []                                      # of a plane that also cuts the solid, the faces of the gap
        for tag, faces in self._faces(sliding, "sliding_boundary").items():
            slides.append(faces[np.isin(_face_keys(np.sort(faces[:, :3], axis=1), self.n), keys)])
            if not len(slides[-1]):
                raise ValueError(f"sliding_boundary tag {tag!r} is not on the exterior boundary of the gap")
        slid = np.concatenate([*slides, np.zeros((0, 6), dtype=int)]).astype(int)
        self.slides = len(slid) > 0
        grounded = np.unique(self.ground_faces)
        if np.any(np.isin(grounded, self.surface)):
            raise ValueError("the ground must not touch the solid")
        still = walls[~np.isin(keys, _face_keys(np.sort(slid[:, :3], axis=1), self.n))]
        a, b, c = (self.points[slid[:, k]] for k in range(3))
        normal = np.abs(np.cross(b - a, c - a))
        axis = np.argmax(normal, axis=1) if len(slid) else np.zeros(0, dtype=int)
        if len(slid) and np.any(np.sort(normal, axis=1)[:, 1] > 1e-9*normal.max(axis=1)):
            raise ValueError("sliding_boundary faces must be planes across the x, the y or the z axis")
        self.moving = []
        self.at_wall = []
        for k in range(3):
            across = np.unique(slid[axis == k])
            held = np.union1d(np.unique(still), across)
            self.moving.append(np.setdiff1d(field_nodes, np.union1d(held, self.surface)))
            self.at_wall.append(np.intersect1d(self.surface, across))
        self.potential = np.setdiff1d(field_nodes, np.union1d(self.surface, grounded))
        n = len(self.linear.nodes)
        corners = self.field.cells[:, :4]
        graph = sp.coo_matrix((np.ones(3*len(corners)), (np.repeat(corners[:, 0], 3), corners[:, 1:].ravel())), (n, n))
        labels = connected_components(graph, directed=False)[1]
        electrodes = np.concatenate([self.surface, grounded])
        if np.setdiff1d(labels[corners[:, 0]], labels[electrodes[electrodes < n]]).size:
            raise ValueError("a part of the gap touches neither electrode")

    def _hold(self, prescribed, in_solid):
        refuse_text("prescribed_displacement", prescribed)
        if not isinstance(prescribed, Mapping) or not prescribed:
            raise ValueError("prescribed_displacement must map tagged_faces of the solid to three of 0 or None")
        held, sides = np.zeros((self.n, 3), dtype=bool), []
        for tag, faces in self._faces(tuple(prescribed), "prescribed_displacement").items():
            try:
                value = tuple(prescribed[tag])
                fine = len(value) == 3 and all(v is None or float(v) == 0.0 for v in value)
            except (TypeError, ValueError):
                fine = False
            if not fine:
                raise ValueError(f"prescribed_displacement[{tag!r}] must be three of 0 (held) or None (free)")
            of_solid = faces[self._belongs(faces, self.solid.cells)]        # a plane of symmetry may cut the gap as well
            if not len(of_solid):
                raise ValueError(f"prescribed_displacement tag {tag!r} is not on the solid")
            held[np.unique(of_solid)] |= np.array([v is not None for v in value])
            sides.append(of_solid)
        # a side held in some directions only may be a plane of symmetry, whether or not the gap slides along it
        whole = held[np.concatenate(sides)].all(axis=1)
        self.partly_held = bool(np.any(whole.any(axis=1) & ~whole.all(axis=1)))
        corners = self.solid.cells[:, :4]
        n = len(self.linear.nodes)
        graph = sp.coo_matrix((np.ones(3*len(corners)), (np.repeat(corners[:, 0], 3), corners[:, 1:].ravel())), (n, n))
        labels = connected_components(graph, directed=False)[1]
        for label in np.unique(labels[corners[:, 0]]):
            part = np.flatnonzero(labels == label)
            x = self.points[part] - self.points[part].mean(axis=0)
            x = x/np.max(np.abs(x))
            rows = []
            for k in range(3):
                move = np.zeros((len(part), 6))
                move[:, k] = 1.0
                move[:, 3:] = np.cross(np.eye(3)[:, None], x[None]).transpose(1, 0, 2)[:, :, k]
                rows.append(move[held[part, k]])
            rows = np.concatenate(rows)
            if len(rows) < 6 or np.linalg.svd(rows, compute_uv=False)[-1] < 1e-9:
                raise ValueError("prescribed_displacement leaves a part of the solid free to move rigidly")
        free = np.zeros((self.n, 3), dtype=bool)
        free[self.solid_nodes] = True
        free &= ~held
        self.held = held
        self.free = np.flatnonzero(free.ravel())

    def _extension(self):
        """Factors of the Laplace extension with the element stiffness 1/volume, one per set of moving nodes."""
        def local(some):
            G = self.field.shape_gradients(some)
            return _dot_products(G*(self.field.w[some]/self.field.volume[some][:, None])[..., None, None], G)
        K = self.field.sum(local)
        self.extend = []
        done = {}
        for moving in self.moving:
            key = moving.tobytes()
            if key not in done:
                rows = K[moving]
                inner = rows[:, moving]
                done[key] = (Factor(inner, dissection(inner, self.points[moving])) if len(moving) else None,
                             rows[:, self.surface])
            self.extend.append(done[key])

    # -- the gap

    def gap_motion(self, u):
        """The motion (n, 3) of the gap's nodes that follows the surface displacement of u."""
        y = np.zeros((self.n, 3))
        y[self.surface] = u[self.surface]
        for k, (moving, (factor, coupling)) in enumerate(zip(self.moving, self.extend)):
            if factor is not None:
                y[moving, k] = -factor.solve(coupling @ u[self.surface, k])
        return y

    def pull_back(self, force):
        """The transpose of gap_motion: forces (n, 3) on the gap's nodes as forces on the solid's surface."""
        out = np.zeros((self.n, 3))
        out[self.surface] = force[self.surface]
        for k, (moving, (factor, coupling)) in enumerate(zip(self.moving, self.extend)):
            if factor is not None:
                out[self.surface, k] -= coupling.T @ factor.solve(force[moving, k])
        return out

    def solve_gap(self, u, tangent=True):
        """The Gap of a solid displacement."""
        F = self.field.gradient(self.gap_motion(u)) + _EYE
        J, inverse = np.linalg.det(F), np.linalg.inv(F)

        weight = self.field.w*J

        def spatial(some):
            return np.matmul(self.field.shape_gradients(some), inverse[some])

        def laplace(some):
            g = spatial(some)
            return _dot_products(g*weight[some][..., None, None], g)
        A = self.field.sum(laplace)
        phi = np.zeros(self.n)
        phi[self.surface] = 1.0
        rows = A[self.potential]
        inner = rows[:, self.potential]
        if self.potential_order is None:
            self.potential_order = dissection(inner, self.points[self.potential])
        factor = Factor(inner, self.potential_order)
        phi[self.potential] = factor.solve(-(rows @ phi))
        e = np.einsum("tqj,tqji->tqi", self.field.gradient(phi[:, None])[:, :, 0], inverse)
        square = np.sum(e*e, axis=2)
        # the Maxwell stress, pulled back: J (e e / 2 I - e x e) F^-T
        stress = 0.5*square[..., None, None]*_EYE - e[..., :, None]*e[..., None, :]
        force = self.field.vector(J[..., None, None]*np.einsum("tqki,tqji->tqkj", stress, inverse))
        energy = 0.5*float(np.sum(self.field.w*J*square))
        if not tangent:
            return Gap(phi, factor, force, None, None, energy)

        def second(some):
            # with g_a = F^-T grad N_a and m_a = e e/2 g_a - (g_a e) e, the second derivatives in the motions of nodes a, b along k, l:
            # m_ak g_bl - m_al g_bk + (g_b e)(e_k g_al - e_l g_ak) + (g_a g_b) e_k e_l
            g, x, w = spatial(some), e[some], weight[some]
            along = np.matmul(g, x[..., None])[..., 0]
            m = (0.5*square[some][..., None, None]*g - along[..., None]*x[:, :, None])*w[..., None, None]
            first = _products(m, g).transpose(0, 1, 3, 2, 4)                             # (t, a, b, k, l)
            other = _products(g[..., None, :]*(x*w[..., None])[:, :, None, :, None], along).transpose(0, 1, 4, 2, 3)
            out = first - np.swapaxes(first, 3, 4) + other - np.swapaxes(other, 3, 4)
            for k in range(3):
                for l in range(k, 3):
                    both = _dot_products(g*(w*x[..., k]*x[..., l])[..., None, None], g)
                    out[..., k, l] += both
                    if l != k:
                        out[..., l, k] += both
            return out

        def mixed(some):
            g, x, w = spatial(some), e[some], weight[some]
            along = np.matmul(g, x[..., None])[..., 0]
            out = _products(g*w[..., None, None], along).transpose(0, 1, 3, 2)           # (g_b e) g_ak
            out = out - _products(along*w[..., None], g)                                # - (g_a e) g_bk
            for k in range(3):
                out[..., k] -= _dot_products(g*(w*x[..., k])[..., None, None], g)
            return out[..., None]
        return Gap(phi, factor, force, self.field.sum(second, 3, 3), self.field.sum(mixed, 3, 1), energy)

    def inverted(self, u):
        """Whether a tetrahedron of the gap or the solid is folded, at the points of the rule or the vertices."""
        y = self.gap_motion(u)
        return any(np.any(np.linalg.det(block.gradient(v, D) + _EYE) <= 0)
                   for block, v in ((self.field, y), (self.solid, u)) for D in (D14, D_VERTICES))

    # -- the solid

    def _solid_stress(self, u):
        F = self.solid.gradient(u) + _EYE
        strain = 0.5*(np.matmul(np.swapaxes(F, -1, -2), F) - _EYE)
        S = self.lam*np.trace(strain, axis1=-2, axis2=-1)[..., None, None]*_EYE + 2*self.mu*strain + self.S0
        return F, S

    def solid_force(self, u):
        F, S = self._solid_stress(u)
        return self.solid.vector(np.matmul(F, S))

    def solid_energy(self, u):
        F = self.solid.gradient(u) + _EYE
        e = 0.5*(np.matmul(np.swapaxes(F, -1, -2), F) - _EYE)
        density = 0.5*self.lam*np.trace(e, axis1=-2, axis2=-1)**2 + self.mu*np.sum(e*e, axis=(-2, -1)) + np.sum(self.S0*e, axis=(-2, -1))
        return float(np.sum(self.solid.w*density))

    def solid_stiffness(self, u):
        """The solid's tangent on its free components."""
        F, S = self._solid_stress(u)

        def local(some):
            f, w = F[some], self.solid.w[some]
            G = self.solid.shape_gradients(some)
            fg = np.matmul(G, np.swapaxes(f, -1, -2))                                  # F grad N_a
            both = _products(fg*w[..., None, None], fg).transpose(0, 1, 3, 2, 4)         # (F G_a)_k (F G_b)_l
            out = self.lam*both + self.mu*np.swapaxes(both, 3, 4)
            out += _dot_products(np.matmul(G, S[some])*w[..., None, None], G)[..., None, None]*_EYE
            B = np.matmul(f, np.swapaxes(f, -1, -2))
            for k in range(3):
                for l in range(k, 3):
                    part = self.mu*_dot_products(G*(w*B[..., k, l])[..., None, None], G)
                    out[..., k, l] += part
                    if l != k:
                        out[..., l, k] += part
            return out
        return self.solid.sum(local, 3, 3)[self.free][:, self.free]

    def solid_factor(self, K):
        """The Factor of a solid_stiffness."""
        if self.solid_order is None:
            self.solid_order = dissection(K, self.points[self.free//3])
        return Factor(K, self.solid_order)

    # -- the coupled problem

    def full(self, x):
        u = np.zeros(3*self.n)
        u[self.free] = x
        return u.reshape(self.n, 3)

    def residual(self, u, beta, gap):
        """R on the free components, and the electric force there per beta."""
        push = self.eps_r*self.pull_back(gap.force).ravel()[self.free]
        return self.solid_force(u).ravel()[self.free] - beta*push, push

    def coupled(self, K, beta, gap):
        """x -> (dR/du) x on the free components, exact: the solid's K less beta times the second derivative of the reduced
        co-energy."""
        def apply(x):
            y = self.gap_motion(self.full(np.ravel(x))).ravel()
            answer = np.zeros(self.n)
            answer[self.potential] = gap.factor.solve(-(gap.yp.T @ y)[self.potential])
            force = (gap.yy @ y + gap.yp @ answer).reshape(self.n, 3)
            return K @ np.ravel(x) - beta*self.eps_r*self.pull_back(force).ravel()[self.free]
        return LinearOperator((len(self.free),)*2, matvec=apply, dtype=float)

    def electric_force(self, gap):
        """(3,) the electric force on the solid over eps0 V^2; the push against a plane of symmetry is left out."""
        force = self.pull_back(gap.force)
        for k, nodes in enumerate(self.at_wall):
            force[nodes, k] = 0.0
        return self.eps_r*force.sum(axis=0)

    def travel(self, u):
        return float(np.max(np.linalg.norm(u[self.surface], axis=1)))/self.gap

    def pressure(self, u, beta):
        """The electric pressure in the narrowest gap the state can have, over Young's modulus."""
        left = max(1.0 - self.travel(u), 1e-3)
        return 0.5*self.eps_r*beta/(self.gap*left)**2

    def lowest(self, operator, reference, factor, count=EIGENVALUES):
        """(ascending lowest eigenvalues of operator relative to the positive definite reference, how many are negative).
        count: how many are asked for at first.

        The eigenvalues are 1 where the voltage and the deflection change nothing, so those that a voltage drives to zero lie
        at the end of the spectrum, where Lanczos converges first."""
        size = operator.shape[0]
        inverse = LinearOperator(operator.shape, matvec=factor.solve, dtype=float)
        while True:
            if count >= size - 1 or size < 60:
                dense = np.stack([operator @ c for c in np.eye(size)], axis=1)
                from scipy.linalg import eigh
                values = eigh(0.5*(dense + dense.T), reference.toarray(), eigvals_only=True)
                return values[:max(count, 1)], int(np.sum(values < 0))
            try:
                values = np.sort(eigsh(operator, k=count, M=reference, Minv=inverse, which="SA", tol=1e-7,
                                       ncv=min(size - 1, max(4*count, 24)), return_eigenvectors=False,
                                       v0=np.random.default_rng(0).standard_normal(size), **arpack_rng("eigsh")))
            except ArpackNoConvergence as exc:
                raise KrylovStall("the lowest eigenvalues of a state did not converge: its stability is not known") from exc
            if values[-1] >= 0:
                return values, int(np.sum(values < 0))
            count *= 2                                  # all found are negative: there may be more


class Factor:
    """The factor of a symmetric matrix whose pivots stay on the diagonal; ``negative`` of them are not positive. By Sylvester's
    law of inertia that is the number of negative eigenvalues."""

    def __init__(self, K, order):
        try:
            self.lu = splu(K[order][:, order].tocsc(), permc_spec="NATURAL", diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))
        except RuntimeError as exc:
            raise ValueError("singular stiffness of the actuated solid or its gap") from exc
        pivots = self.lu.U.diagonal()
        if not np.array_equal(self.lu.perm_r, self.lu.perm_c) or not np.all(np.isfinite(pivots)):
            raise ValueError("a stiffness of the actuated solid has no symmetric factorization")
        self.order, self.negative = order, int(np.sum(pivots <= 0))

    def solve(self, right):
        out = np.empty(len(right))
        out[self.order] = self.lu.solve(np.asarray(right, dtype=float)[self.order])
        return out


def dissection(K, points, leaf=60):
    """An elimination order of a symmetric matrix whose unknown i sits at points[i]: halves by coordinates, each before the
    unknowns that separate them. Several unknowns at one point stay together. In 3D it leaves far less fill than minimum degree."""
    K = K.tocsr()
    inside = np.zeros(K.shape[0])

    def split(ids):
        if len(ids) <= leaf:
            return [ids]
        x = points[ids]
        k = int(np.argmax(np.ptp(x, axis=0)))
        left = x[:, k] <= np.median(x[:, k])
        if left.all():
            left = x[:, k] < x[:, k].max()
        if not left.any() or left.all():
            return [ids]
        a, b = ids[left], ids[~left]
        inside[b] = 1.0
        near_b = K[a] @ inside != 0
        inside[b] = 0.0
        inside[a] = 1.0
        near_a = K[b] @ inside != 0
        inside[a] = 0.0
        if near_b.sum() <= near_a.sum():
            return split(a[~near_b]) + split(b) + [a[near_b]]
        return split(a) + split(b[~near_a]) + [b[near_a]]
    return np.concatenate(split(np.arange(K.shape[0])))


def bordered_solve(operator, column, row, corner, factor, right, last):
    """(x, b) of [[operator, column], [row, corner]] (x, b) = (right, last), by GMRES with the solid's factor."""
    size = len(right)
    c = factor.solve(column)
    pivot = corner - row @ c

    def precondition(v):
        a = factor.solve(v[:-1])
        b = (v[-1] - row @ a)/pivot
        return np.append(a - b*c, b)

    def apply(v):
        return np.append(operator @ v[:-1] + column*v[-1], row @ v[:-1] + corner*v[-1])
    if pivot == 0 or not np.isfinite(pivot):
        raise KrylovStall("the coupled step has no preconditioner")
    # left preconditioning: the tolerance is that of the displacement, not of the force
    shape = (size + 1, size + 1)
    system = LinearOperator(shape, matvec=lambda v: precondition(apply(np.ravel(v))), dtype=float)
    goal = precondition(np.append(right, last))
    if not np.any(goal):
        return np.zeros(size), 0.0
    x, info = gmres(system, goal, rtol=KRYLOV, atol=0.0, restart=KRYLOV_MAX, maxiter=1)
    if info or not np.all(np.isfinite(x)):
        raise KrylovStall(f"the coupled solve did not reach {KRYLOV:g} in {KRYLOV_MAX} iterations")
    return x[:-1], float(x[-1])


def _face_keys(corners, n):
    corners = np.asarray(corners, dtype=object if n > 2_000_000 else np.int64).reshape(-1, 3)
    return (corners[:, 0]*n + corners[:, 1])*n + corners[:, 2]


def _distances(points, triangles):
    """The distance of each point to the nearest of the triangles (P, 3, 3)."""
    a, ab, ac = triangles[:, 0], triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0]
    out = np.empty(len(points))
    edges = [(a, ab), (a, ac), (triangles[:, 1], ac - ab)]
    aa, bb, cc = np.sum(ab*ab, 1), np.sum(ab*ac, 1), np.sum(ac*ac, 1)
    det = aa*cc - bb*bb
    for start in range(0, len(points), 256):
        p = points[start:start + 256, None]
        r = p - a
        d1, d2 = np.sum(r*ab, 2), np.sum(r*ac, 2)
        s, t = (cc*d1 - bb*d2)/det, (aa*d2 - bb*d1)/det
        inside = (s >= 0) & (t >= 0) & (s + t <= 1)
        best = np.where(inside, np.linalg.norm(r - s[..., None]*ab - t[..., None]*ac, axis=2), np.inf)
        for origin, along in edges:
            v = p - origin
            m = np.clip(np.sum(v*along, 2)/np.sum(along*along, 1), 0, 1)
            best = np.minimum(best, np.linalg.norm(v - m[..., None]*along, axis=2))
        out[start:start + 256] = best.min(axis=1)
    return out
