# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent frictionless contact solve for the CAD contact corpus (cad_contact_cases.json), written on
scikit-fem and SciPy only: no galerkin, meshloom or simcase. Linear elasticity at order 1 or 2 (scikit-fem's
ElementTetP1 or ElementTetP2 on a four-node mesh) and the discretization of the contact that contract version 17
section 11.5 states, written here on its own: the pressure carried at the vertices of the slave's contact area and
linear between them, at both orders; the gap of the study's order, g = (u_master - u_slave) . n, weighed by each
vertex's hat function over the slave's triangles, with n the true normal of the slave's surface at each node (a
callback; the triangle's own normal where none is given); the conditions g_i >= 0, p_i >= 0, p_i g_i = 0 on the
weighted gaps g_i and the vertex pressures p_i, solved by a primal-dual active set.

The weights are exact on a straight triangle of area A: at order 1 the P1 x P1 surface mass (A / 6 on its diagonal,
A / 12 off it); at order 2 the P1 x P2 mass, A / 30 against the vertex's own quadratic function, -A / 60 against another
vertex's, 2 A / 15 against a midpoint on one of its edges and A / 15 against the opposite one. Each vertex's row sums to
A / 3, so a uniform pressure gives the consistent nodal load of a uniform traction exactly (the patch test).

The two sides must be meshed with coincident nodes on the contact area (vertices, and edge midpoints at order 2) and
the same triangles there, as the CAD mesher gives a contact pair (section 11.2).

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


# the P1 x P2 weights on a triangle, per unit area: rows the three vertices, columns the three vertices then the
# midpoints of the edges (0, 1), (1, 2), (2, 0)
_P1P2 = np.array([[1 / 30, -1 / 60, -1 / 60, 2 / 15, 1 / 15, 2 / 15],
                  [-1 / 60, 1 / 30, -1 / 60, 2 / 15, 2 / 15, 1 / 15],
                  [-1 / 60, -1 / 60, 1 / 30, 1 / 15, 2 / 15, 2 / 15]])
_P1P1 = (np.ones((3, 3)) + np.eye(3)) / 12


class Problem:
    """A contact problem on ``nodes`` (N, 3) m, ``tets`` (M, 4), ``body`` (M,) the body of each tetrahedron.

    ``young`` and ``poisson``: per body (sequences). Supports and loads select the boundary facets of one body whose
    three corners satisfy ``where(x) -> bool array`` (x of shape (3, n)): ``fix(body, where, components, value=0.0)``,
    ``pressure(body, where, pa)`` (along the inward normal), ``force(body, where, newton)`` (a total force spread
    uniformly over the facets' area). ``contact(slave, master, where, normal=None)``: the slave's facets ``where``
    selects, paired with the master's coincident nodes; ``normal(x) -> (3, n)`` the slave surface's outward unit
    normal at points x (None: each triangle's own)."""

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
        self.contacts = []              # per contact: slave facets, normals, node map
        self._facets = None

    def _body_facets(self, k):
        if self._facets is None:
            self._facets = {}
            for f in self.mesh.boundary_facets():
                self._facets.setdefault(int(self.body[self.mesh.f2t[0, f]]), []).append(int(f))
        return np.array(self._facets.get(k, []), dtype=np.int64)

    def _select(self, k, where):
        """The body's boundary facets whose three corners all satisfy ``where`` (on a curved face the corners lie on
        the surface, a facet's midpoint does not)."""
        facets = self._body_facets(k)
        keep = np.ones(len(facets), dtype=bool)
        for row in self.mesh.facets[:, facets]:
            keep &= np.asarray(where(self.mesh.p[:, row]), bool)
        return facets[keep]

    def _facet_geometry(self, facets):
        p = self.mesh.p[:, self.mesh.facets[:, facets]]          # (3, 3 corners, F)
        cross = np.cross((p[:, 1] - p[:, 0]).T, (p[:, 2] - p[:, 0]).T)
        area = 0.5 * np.linalg.norm(cross, axis=1)
        normal = cross / (2 * area[:, None])
        tet = self.mesh.f2t[0, facets]
        inner = self.mesh.p[:, self.mesh.t[:, tet]].mean(axis=1).T
        flip = np.einsum("ij,ij->i", normal, p.mean(axis=1).T - inner) < 0
        normal[flip] *= -1
        return area, normal

    def fix(self, k, where, components, value=0.0):
        dofs = self.basis.get_dofs(facets=self._select(k, where))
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
        self._traction(self._select(k, where), lambda w: -pa * w.n)

    def force(self, k, where, newton):
        facets = self._select(k, where)
        area, _ = self._facet_geometry(facets)
        t = np.asarray(newton, float) / area.sum()
        self._traction(facets, lambda w: np.broadcast_to(t[:, None, None], (3,) + w.x.shape[1:]))

    def contact(self, slave, master, where, normal=None, tol=1e-10):
        """Pair the slave's facets ``where`` selects with the master's coincident nodes."""
        from scipy.spatial import cKDTree
        facets = self._select(slave, where)
        area, tri_normal = self._facet_geometry(facets)
        locs = self.basis.doflocs
        sx = self.basis.get_dofs(facets=facets).all("u^1")
        mx = self.basis.get_dofs(facets=self._body_facets(master)).all("u^1")
        s_tree, m_tree = cKDTree(locs[:, sx].T), cKDTree(locs[:, mx].T)
        corners = self.mesh.facets[:, facets]
        p = self.mesh.p
        nodes_of = []                   # per facet: the x-dofs (slave, master) of its 3 or 6 nodes
        points = []
        for j in range(len(facets)):
            a, b, c = corners[:, j]
            pts = [p[:, a], p[:, b], p[:, c]]
            if self.order == 2:
                pts += [(p[:, a] + p[:, b]) / 2, (p[:, b] + p[:, c]) / 2, (p[:, c] + p[:, a]) / 2]
            pts = np.array(pts)
            ds, js = s_tree.query(pts)
            dm, jm = m_tree.query(pts)
            if np.max(ds) > tol or np.max(dm) > tol:
                raise ValueError("a contact facet's nodes have no coincident node on both sides")
            nodes_of.append((sx[js], mx[jm]))
            points.append(pts)
        points = np.array(points)                                # (F, 3 or 6, 3)
        if normal is None:
            normals = np.repeat(tri_normal[:, None, :], points.shape[1], axis=1)
        else:
            flat = points.reshape(-1, 3).T
            n = np.asarray(normal(flat), float).T
            normals = (n / np.linalg.norm(n, axis=1, keepdims=True)).reshape(points.shape)
        self.contacts.append({"facets": facets, "area": area, "corners": corners, "nodes": nodes_of,
                              "normals": normals, "slave": slave, "master": master})

    def contact_rows(self):
        """The weighted-gap matrix (rows: the slave vertices of every contact, in order), each row's weight (m2, the
        integral of the vertex's hat function) and the rows' vertex ids and contact index."""
        import scipy.sparse as sp
        weights = _P1P2 if self.order == 2 else _P1P1
        row_of, rows, cols, vals, weight, vertex, which = {}, [], [], [], [], [], []
        for k, c in enumerate(self.contacts):
            for j in range(len(c["facets"])):
                s_nodes, m_nodes = c["nodes"][j]
                for i_local, v in enumerate(c["corners"][:, j]):
                    key = (k, int(v))
                    if key not in row_of:
                        row_of[key] = len(weight)
                        weight.append(0.0)
                        vertex.append(int(v))
                        which.append(k)
                    r = row_of[key]
                    weight[r] += c["area"][j] / 3
                    for n_local in range(weights.shape[1]):
                        w = c["area"][j] * weights[i_local, n_local]
                        nrm = c["normals"][j, n_local]
                        for comp in range(3):
                            rows += [r, r]
                            cols += [int(m_nodes[n_local]) + comp, int(s_nodes[n_local]) + comp]
                            vals += [w * nrm[comp], -w * nrm[comp]]
        B = sp.csr_matrix((vals, (rows, cols)), shape=(len(weight), self.basis.N))
        return B, np.array(weight), np.array(vertex), np.array(which)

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


def solve(problem, max_iterations=200):
    """The frictionless contact solution: ``{"u", "pressure", "weight", "gap", "active", "vertex", "contact",
    "normal_force", "iterations"}``: the displacement (dofs), each slave vertex's pressure (Pa) and hat-function
    weight (m2), its weighted gap over that weight (m), the vertices pressing, their mesh vertex ids and contact
    index, the total normal force of each contact (N, sum of p w) and the active set's steps. Starts with every vertex
    pressing; raises when it does not settle."""
    import scipy.sparse as sp
    from scipy.sparse.linalg import spsolve
    K = problem.stiffness().tocsr()
    n = K.shape[0]
    fixed = np.array(sorted(problem.fixed), dtype=np.int64)
    u_fixed = np.zeros(n)
    u_fixed[fixed] = [problem.fixed[d] for d in fixed]
    free = np.setdiff1d(np.arange(n), fixed)
    B, weight, vertex, which = problem.contact_rows()
    live = np.asarray(abs(B[:, free]).sum(axis=1)).ravel() > 0   # a vertex with every component held carries nothing
    rhs_base = problem.load - K @ u_fixed
    # the constraint rows scaled to the stiffness (weights in m2 against stiffnesses near E h): the saddle system keeps
    # its digits; the pressures are scaled back
    scale = float(np.mean(np.abs(K.diagonal()))) / max(float(np.mean(weight)), 1e-300) if len(weight) else 1.0
    Kff, Bf, g0 = K[free][:, free], scale * B[:, free], scale * (B @ u_fixed)
    active = live.copy()
    for it in range(1, max_iterations + 1):
        a = np.flatnonzero(active)
        system = sp.bmat([[Kff, -Bf[a].T], [Bf[a], None]], format="csc") if len(a) else Kff.tocsc()
        sol = spsolve(system, np.concatenate([rhs_base[free], -g0[a]]))
        u = u_fixed.copy()
        u[free] = sol[:len(free)]
        p = np.zeros(len(weight))
        p[a] = scale * sol[len(free):]
        gap = (B @ u) / np.where(weight > 0, weight, 1)
        p_tol = 1e-10 * max(np.max(np.abs(p), initial=0.0), 1e-300)
        g_tol = 1e-10 * max(np.max(np.abs(u)), 1e-300)
        new = live & ((active & (p > -p_tol)) | (~active & (gap < -g_tol)))
        if np.array_equal(new, active):
            force = np.array([np.sum((p * weight)[which == k]) for k in range(len(problem.contacts))])
            return {"u": u, "pressure": p, "weight": weight, "gap": gap, "active": active, "vertex": vertex,
                    "contact": which, "normal_force": force, "iterations": it}
        active = new
    raise RuntimeError("the active set did not settle")
