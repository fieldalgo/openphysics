# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent frictionless contact solve for the CAD contact corpus (cad_contact_cases.json), written on
scikit-fem and SciPy only: no galerkin, meshloom or simcase. Linear elasticity at order 1 or 2 (scikit-fem's
ElementTetP1 or ElementTetP2 on a four-node mesh), contact between pairs of coincident nodes (node to node), each
pair's gap g = (u_master - u_slave) . n along the slave's outward normal at that node, the conditions g >= 0,
lambda >= 0, lambda g = 0 on the pairs' forces lambda, solved by a primal-dual active set.

Node to node on coincident nodes is a discretization of its own: the engine's (cad_document_v17.md section 11.5) need
not be this one. The corpus compares the two only through measures a discretization changes by a known amount (the
total force, which statics fixes, and the area, pressing set and gap at tolerances taken from this solve's own
convergence), never pressure by pressure.

Lazy imports: scikit-fem is an optional tool (crosscheck.require_tool)."""
import numpy as np

__all__ = ["Problem", "box_mesh", "merge", "solve"]


def box_mesh(xs, ys, zs):
    """A structured tetrahedral mesh of the box spanned by the coordinate arrays (m): nodes (N, 3), tets (M, 4)."""
    from skfem import MeshTet
    m = MeshTet.init_tensor(np.asarray(xs, float), np.asarray(ys, float), np.asarray(zs, float))
    return m.p.T.copy(), m.t.T.copy()


def merge(parts):
    """Bodies side by side in one mesh with no node shared: [(nodes, tets), ...] -> nodes, tets, body of each tet."""
    nodes, tets, body, offset = [], [], [], 0
    for k, (n, t) in enumerate(parts):
        nodes.append(np.asarray(n, float))
        tets.append(np.asarray(t, np.int64) + offset)
        body.append(np.full(len(t), k))
        offset += len(n)
    return np.vstack(nodes), np.vstack(tets), np.concatenate(body)


class Problem:
    """A contact problem on ``nodes`` (N, 3) m, ``tets`` (M, 4), ``body`` (M,) the body of each tetrahedron.

    ``young`` and ``poisson``: per body (sequences). Supports and loads are selected by a predicate on points
    ``where(x) -> bool array`` (x of shape (3, n)) restricted to the boundary facets of one body:
    ``fix(body, where, components, value=0.0)``, ``pressure(body, where, pa)`` (along the inward normal),
    ``force(body, where, newton)`` (a total force spread uniformly over the facets' area).
    ``contact(slave, master, where)``: the coincident node pairs of the two bodies on the facets ``where`` selects of
    the slave, the slave's outward normal at each node the area-weighted mean of its facets' normals."""

    def __init__(self, nodes, tets, body, young, poisson, order=1):
        from skfem import Basis, ElementTetP1, ElementTetP2, ElementVector, MeshTet
        self.mesh = MeshTet(np.ascontiguousarray(np.asarray(nodes, float).T), np.ascontiguousarray(np.asarray(tets).T))
        self.body = np.asarray(body)
        self.young = np.asarray(young, float)[self.body]
        self.poisson = np.asarray(poisson, float)[self.body]
        element = ElementVector(ElementTetP2() if order == 2 else ElementTetP1())
        self.basis = Basis(self.mesh, element, intorder=2 * order)
        self.order = order
        self.fixed = {}                 # dof -> value
        self.load = np.zeros(self.basis.N)
        self.pairs = []                 # (slave dof triple, master dof triple, normal)
        self._facets = None

    # boundary facets of each body, with their outward normals
    def _body_facets(self, k):
        m = self.mesh
        if self._facets is None:
            self._facets = {}
            f2t = m.f2t
            for f in m.boundary_facets():
                self._facets.setdefault(int(self.body[f2t[0, f]]), []).append(int(f))
            # facets shared by two tets of different bodies are not boundary facets of the merged mesh unless the
            # bodies share nodes, which merge() never does
        return np.array(self._facets.get(k, []), dtype=np.int64)

    def _select(self, k, where):
        """The body's boundary facets whose three corners all satisfy ``where`` (on a curved face the corners lie on
        the surface, a facet's midpoint does not)."""
        facets = self._body_facets(k)
        corners = self.mesh.facets[:, facets]
        keep = np.ones(len(facets), dtype=bool)
        for row in corners:
            keep &= np.asarray(where(self.mesh.p[:, row]), bool)
        return facets[keep]

    def _facet_geometry(self, facets):
        p = self.mesh.p[:, self.mesh.facets[:, facets]]          # (3, 3 corners, F)
        cross = np.cross((p[:, 1] - p[:, 0]).T, (p[:, 2] - p[:, 0]).T)
        area = 0.5 * np.linalg.norm(cross, axis=1)
        normal = cross / (2 * area[:, None])
        # orient outward: away from the tet the facet belongs to
        tet = self.mesh.f2t[0, facets]
        inner = self.mesh.p[:, self.mesh.t[:, tet]].mean(axis=1).T
        flip = np.einsum("ij,ij->i", normal, p.mean(axis=1).T - inner) < 0
        normal[flip] *= -1
        return area, normal

    def fix(self, k, where, components, value=0.0):
        facets = self._select(k, where)
        dofs = self.basis.get_dofs(facets=facets)
        for c in components:
            for d in dofs.all(f"u^{c + 1}"):
                self.fixed[int(d)] = float(value)

    def _traction(self, facets, vector_of):
        from skfem import FacetBasis, LinearForm
        from skfem.helpers import dot
        fb = FacetBasis(self.mesh, self.basis.elem, facets=facets, intorder=2 * self.order)

        @LinearForm
        def form(v, w):
            return dot(vector_of(w), v)
        self.load += form.assemble(fb)

    def pressure(self, k, where, pa):
        facets = self._select(k, where)
        self._traction(facets, lambda w: -pa * w.n)

    def force(self, k, where, newton):
        facets = self._select(k, where)
        area, _ = self._facet_geometry(facets)
        t = np.asarray(newton, float) / area.sum()
        self._traction(facets, lambda w: np.broadcast_to(t[:, None, None], (3,) + w.x.shape[1:]))

    def contact(self, slave, master, where, tol=1e-12):
        facets = self._select(slave, where)
        area, normal = self._facet_geometry(facets)
        # slave nodes on these facets (vertices and, at order 2, edge midpoints) with an area-weighted normal
        locs = self.basis.doflocs
        sdofs = self.basis.get_dofs(facets=facets)
        node_normal = {}
        corners = self.mesh.facets[:, facets]
        for j in range(len(facets)):
            for a in corners[:, j]:
                node_normal.setdefault(int(a), np.zeros(3))
                node_normal[int(a)] += area[j] * normal[j]
        mfacets = self._body_facets(master)
        mdofs = self.basis.get_dofs(facets=mfacets)
        mx = mdofs.all("u^1")
        mpos = locs[:, mx].T
        from scipy.spatial import cKDTree
        tree = cKDTree(mpos)
        sx, sy, sz = sdofs.all("u^1"), sdofs.all("u^2"), sdofs.all("u^3")
        vertex_of = self._vertex_of_dof()
        for dx, dy, dz in zip(sx, sy, sz):
            x = locs[:, dx]
            dist, i = tree.query(x)
            if dist > tol:
                continue
            mdx = int(mx[i])
            n = self._normal_at(dx, node_normal, vertex_of, facets)
            mt = (mdx, mdx + 1, mdx + 2)
            assert (dy, dz) == (dx + 1, dx + 2) and np.allclose(locs[:, list(mt)], x[:, None], atol=tol)
            self.pairs.append(((int(dx), int(dy), int(dz)), mt, n))

    def _vertex_of_dof(self):
        return {int(d): v for v, d in enumerate(self.basis.nodal_dofs[0])}

    def _normal_at(self, dof_x, node_normal, vertex_of, facets):
        if dof_x in vertex_of:
            n = node_normal[vertex_of[dof_x]]
        else:                                   # an edge midpoint: the mean of its two ends' normals
            x = self.basis.doflocs[:, dof_x]
            ends = [v for v in node_normal if np.linalg.norm(self.mesh.p[:, v] - x) < 0.75 * self._edge_scale(facets)]
            best = sorted(ends, key=lambda v: np.linalg.norm(self.mesh.p[:, v] - x))[:2]
            n = node_normal[best[0]] + node_normal[best[1]]
        return n / np.linalg.norm(n)

    def _edge_scale(self, facets):
        e = self.mesh.p[:, self.mesh.facets[:, facets]]
        return float(np.max(np.linalg.norm(e[:, 1] - e[:, 0], axis=0)))

    def stiffness(self):
        from skfem import BilinearForm
        from skfem.helpers import ddot, sym_grad, trace
        e = np.repeat(self.young[:, None], self.basis.X.shape[-1], axis=1)
        nu = np.repeat(self.poisson[:, None], self.basis.X.shape[-1], axis=1)

        @BilinearForm
        def elasticity(u, v, w):
            lam = w["E"] * w["nu"] / ((1 + w["nu"]) * (1 - 2 * w["nu"]))
            mu = w["E"] / (2 * (1 + w["nu"]))
            eu, ev = sym_grad(u), sym_grad(v)
            return 2 * mu * ddot(eu, ev) + lam * trace(eu) * trace(ev)
        return elasticity.assemble(self.basis, E=e, nu=nu)


def solve(problem, max_iterations=100):
    """The frictionless contact solution: ``{"u", "lambda", "gap", "active", "iterations", "pairs"}``: the displacement
    (dofs), each pair's force lambda (N, along the slave normal, pushing the sides apart) and gap (m), and the pairs
    pressing. Primal-dual active set, starting with every pair pressing; raises when it does not settle."""
    import scipy.sparse as sp
    from scipy.sparse.linalg import spsolve
    K = problem.stiffness().tocsr()
    n = K.shape[0]
    f = problem.load.copy()
    fixed = np.array(sorted(problem.fixed), dtype=np.int64)
    values = np.array([problem.fixed[d] for d in fixed])
    free = np.setdiff1d(np.arange(n), fixed)
    rows, cols, vals = [], [], []
    for i, (s, m, nrm) in enumerate(problem.pairs):
        for c in range(3):
            rows += [i, i]
            cols += [m[c], s[c]]
            vals += [nrm[c], -nrm[c]]
    B = sp.csr_matrix((vals, (rows, cols)), shape=(len(problem.pairs), n))
    # a pair whose six components are all prescribed carries no unknown: its gap is set by the supports alone
    held = np.zeros(n, dtype=bool)
    held[fixed] = True
    live = np.array([not all(held[d] for d in (*s, *m)) for s, m, _ in problem.pairs], dtype=bool)
    problem.pairs = [p for p, keep in zip(problem.pairs, live) if keep]
    B = B[np.flatnonzero(live)]
    u_fixed = np.zeros(n)
    u_fixed[fixed] = values
    rhs_base = f - K @ u_fixed
    active = np.ones(len(problem.pairs), dtype=bool)
    Kff = K[free][:, free]
    Bf = B[:, free]
    g0 = B @ u_fixed
    for it in range(1, max_iterations + 1):
        a = np.flatnonzero(active)
        Ba = Bf[a]
        system = sp.bmat([[Kff, -Ba.T], [Ba, None]], format="csc")
        rhs = np.concatenate([rhs_base[free], -g0[a]])
        sol = spsolve(system, rhs)
        u = u_fixed.copy()
        u[free] = sol[:len(free)]
        lam = np.zeros(len(problem.pairs))
        lam[a] = sol[len(free):]
        gap = B @ u
        # a relative tolerance on both tests: at order 2 the forces at a face's corners are near zero (the
        # consistent load of a uniform traction on a quadratic triangle has no corner share), and their sign is rounding
        lam_tol = 1e-10 * max(np.max(np.abs(lam), initial=0.0), 1e-300)
        gap_tol = 1e-10 * max(np.max(np.abs(u)), 1e-300)
        new = (active & (lam > -lam_tol)) | (~active & (gap < -gap_tol))
        if np.array_equal(new, active):
            return {"u": u, "lambda": lam, "gap": gap, "active": active, "iterations": it, "pairs": problem.pairs}
        active = new
    raise RuntimeError("the active set did not settle")
