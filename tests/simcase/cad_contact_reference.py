# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent frictionless contact solve for the CAD contact corpus (cad_contact_cases.json), written on
scikit-fem and SciPy only: no galerkin, meshloom or simcase. Linear elasticity at order 1 or 2 (scikit-fem's
ElementTetP1 or ElementTetP2 on a four-node mesh) and the discretization of the contact that contract version 17
section 11.5 states, written here on its own: the pressure carried at the vertices of the slave's contact area and
linear between them, at both orders; the gap of the study's order, g = (u_master - u_slave) . n, weighed by each
vertex's hat function over the slave's triangles, with n the true normal of the slave's surface (a callback: at
each node, or with facet_normal at each point of a quadrature rule as section 11.5 states; the triangle's own normal
where none is given); the conditions g_i >= 0, p_i >= 0, p_i g_i = 0 on the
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

    def __init__(self, nodes, tets, body, young, poisson, order=1, edge_nodes=None, intorder=None, contact_points=6):
        """``edge_nodes``: at order 2, {(a, b): (3,) m} the place of each edge's middle node (a < b, vertex indices),
        for curved elements (element_shape curved): the mesh is then scikit-fem's isoparametric MeshTet2 with those
        nodes, and the contact is integrated over the curved six-node facets."""
        from skfem import Basis, ElementTetP1, ElementTetP2, ElementVector, MeshTet
        self.mesh = MeshTet(np.ascontiguousarray(np.asarray(nodes, float).T), np.ascontiguousarray(np.asarray(tets).T))
        self.edge_pos = None
        if order == 2 and edge_nodes is not None:
            from dataclasses import replace

            from skfem import MeshTet2
            curved = MeshTet2.from_mesh(self.mesh)
            doflocs = curved.doflocs.copy()
            nv = self.mesh.p.shape[1]
            for e, (a, b) in enumerate(curved.edges.T.tolist()):
                doflocs[:, nv + e] = edge_nodes[(min(a, b), max(a, b))]
            self.mesh = replace(curved, doflocs=doflocs)
            self.edge_pos = {k: np.asarray(v, float) for k, v in edge_nodes.items()}
        self.body = np.asarray(body)
        self.young = np.asarray(young, float)[self.body]
        self.poisson = np.asarray(poisson, float)[self.body]
        element = ElementVector(ElementTetP2() if order == 2 else ElementTetP1())
        # intorder: the volume and load rules' degree (2 order by default, exact on straight elements; 8 on curved ones,
        # whose integrands are not polynomials: on CT34 the side force moves 2e-5 from 4 to 8); contact_points:
        # the Gauss points per direction of the collapsed rule on each contact facet (6: 36 points)
        self.intorder = intorder or (8 if order == 2 and edge_nodes is not None else 2 * order)
        self.contact_points = contact_points
        self.basis = Basis(self.mesh, element, intorder=self.intorder)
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
        fb = FacetBasis(self.mesh, self.basis.elem, facets=facets, intorder=self.intorder)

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

    def contact(self, slave, master, where, normal=None, tol=1e-10, facet_normal=None):
        """Pair the slave's facets ``where`` selects with the master's coincident nodes. ``facet_normal(x, n, c) -> (3,
        q)``, in place of ``normal``: the normal at points x (3, q) of facets with outward normals n (3, q) and corners
        c (q, 3, 3), for a surface known on some of the facets; it is taken at each point of a quadrature rule on the
        facet (section 11.5: at each point where the gap is weighed), not at the nodes."""
        from scipy.spatial import cKDTree
        facets = self._select(slave, where)
        # a facet is paired only where the master has the coincident facet: a facet of another face of the slave whose
        # three corners all lie on the contact's rim (a coarse mesh of a round rim) is not part of the contact area
        def key(fs):
            return {tuple(np.round(self.mesh.p[:, self.mesh.facets[:, f]].mean(axis=1) * 1e12).astype(np.int64)): f
                    for f in fs}
        on_master = key(self._body_facets(master))
        facets = np.array([f for c, f in key(facets).items() if c in on_master], dtype=np.int64)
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
                pts += [self._middle(a, b), self._middle(b, c), self._middle(c, a)]
            pts = np.array(pts)
            ds, js = s_tree.query(pts)
            dm, jm = m_tree.query(pts)
            if np.max(ds) > tol or np.max(dm) > tol:
                raise ValueError("a contact facet's nodes have no coincident node on both sides")
            nodes_of.append((sx[js], mx[jm]))
            points.append(pts)
        points = np.array(points)                                # (F, 3 or 6, 3)
        part, hat = None, None
        if facet_normal is not None:
            normals = np.repeat(tri_normal[:, None, :], points.shape[1], axis=1)
            part = self._weighed(points[:, :3], area, tri_normal, facet_normal,
                                 six=points if self.edge_pos is not None else None)
            hat = self._hat
        elif normal is None:
            normals = np.repeat(tri_normal[:, None, :], points.shape[1], axis=1)
        else:
            flat = points.reshape(-1, 3).T
            n = np.asarray(normal(flat), float).T
            normals = (n / np.linalg.norm(n, axis=1, keepdims=True)).reshape(points.shape)
        self.contacts.append({"facets": facets, "area": area, "corners": corners, "nodes": nodes_of,
                              "normals": normals, "facet_normals": tri_normal, "part": part, "hat": hat,
                              "slave": slave, "master": master})

    def _middle(self, a, b):
        a, b = int(a), int(b)
        if self.edge_pos is not None:
            return self.edge_pos[(min(a, b), max(a, b))]
        return (self.mesh.p[:, a] + self.mesh.p[:, b]) / 2

    def _weighed(self, corners, area, tri_normal, facet_normal, six=None):
        """Per facet (F, 3, nodes, 3): the integral over the straight facet of psi_a N_c n, psi_a the hat of its
        vertex a, N_c the shape function of its node c at the study's order, n the callback's normal at each point of
        a 36-point collapsed Gauss rule (exact to degree 10 where n is constant)."""
        x, w = np.polynomial.legendre.leggauss(self.contact_points)
        x, w = (x + 1) / 2, w / 2
        a, b = np.meshgrid(x, x, indexing="ij")
        l1, l2 = a.ravel(), (b * (1 - a)).ravel()
        bary = np.column_stack([1 - l1 - l2, l1, l2])                    # (q, 3)
        weight = (2 * np.outer(w, w) * (1 - a)).ravel()                   # sums to 1
        if self.order == 2:
            l0 = bary[:, 0]
            shape = np.column_stack([l0 * (2 * l0 - 1), l1 * (2 * l1 - 1), l2 * (2 * l2 - 1),
                                     4 * l0 * l1, 4 * l1 * l2, 4 * l2 * l0])
        else:
            shape = bary
        q = len(weight)
        if six is None:
            pts = np.einsum("qc,fci->fqi", bary, corners).reshape(-1, 3)
            da = np.outer(area, weight)                                   # (F, q) the area weight of each point
            own = np.repeat(tri_normal, q, axis=0)
        else:
            # curved six-node facets: x(xi) = sum N_c X_c, dA = |x_1 x x_2| dxi over the reference triangle (area 1/2)
            l0 = bary[:, 0]
            d1 = np.column_stack([1 - 4 * l0, 4 * l1 - 1, 0 * l0, 4 * (l0 - l1), 4 * l2, -4 * l2])
            d2 = np.column_stack([1 - 4 * l0, 0 * l0, 4 * l2 - 1, -4 * l1, 4 * l1, 4 * (l0 - l2)])
            quad = np.column_stack([l0 * (2 * l0 - 1), l1 * (2 * l1 - 1), l2 * (2 * l2 - 1), 4 * l0 * l1, 4 * l1 * l2,
                                    4 * l2 * l0])
            pts = np.einsum("qc,fci->fqi", quad, six).reshape(-1, 3)
            cross = np.cross(np.einsum("qc,fci->fqi", d1, six), np.einsum("qc,fci->fqi", d2, six))
            cross *= np.sign(np.einsum("fqi,fi->fq", cross, tri_normal))[..., None]
            jac = np.linalg.norm(cross, axis=-1)
            da = 0.5 * weight[None, :] * jac
            own = (cross / jac[..., None]).reshape(-1, 3)
        n = np.asarray(facet_normal(pts.T, own.T, np.repeat(corners, q, axis=0)), float).T
        n = (n / np.linalg.norm(n, axis=1, keepdims=True)).reshape(len(corners), q, 3)
        self._hat = np.einsum("fq,qa->fa", da, bary)                      # each corner's hat integral (m2)
        return np.einsum("fq,qa,qc,fqi->faci", da, bary, shape, n)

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
                    weight[r] += c["area"][j] / 3 if c["hat"] is None else c["hat"][j, i_local]
                    for n_local in range(weights.shape[1]):
                        if c["part"] is None:
                            wn = c["area"][j] * weights[i_local, n_local] * c["normals"][j, n_local]
                        else:
                            wn = c["part"][j, i_local, n_local]
                        for comp in range(3):
                            rows += [r, r]
                            cols += [int(m_nodes[n_local]) + comp, int(s_nodes[n_local]) + comp]
                            vals += [wn[comp], -wn[comp]]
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


def solve(problem, max_iterations=200, nnls_fallback=False):
    """The frictionless contact solution: ``{"u", "pressure", "weight", "gap", "active", "vertex", "contact",
    "normal_force", "iterations"}``: the displacement (dofs), each slave vertex's pressure (Pa) and hat-function
    weight (m2), its weighted gap over that weight (m), the vertices pressing, their mesh vertex ids and contact
    index, the total normal force of each contact (N, sum of p w) and the active set's steps. Starts with every vertex
    pressing; raises when it does not settle, unless ``nnls_fallback``: then it solves the same complementarity as a
    convex problem (_solve_nnls; ``iterations`` "nnls")."""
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
    if not nnls_fallback:
        raise RuntimeError("the active set did not settle")
    return _solve_nnls(problem, Kff, Bf, g0, rhs_base, free, u_fixed, scale, live, B, weight, vertex, which)


def _solve_nnls(problem, Kff, Bf, g0, rhs_base, free, u_fixed, scale, live, B, weight, vertex, which):
    """The same contact problem where the active set cycles: its pressures minimise 1/2 l^T S l + q^T l over l >= 0,
    S = B K^-1 B^T on the live vertices (symmetric positive definite), q the gaps with no pressure: a convex problem,
    solved by Lawson and Hanson's NNLS on S's Cholesky factor, which ends in finitely many steps. The answer is the
    same complementarity (pressure >= 0, gap >= 0, one of them zero) the active set seeks."""
    import scipy.linalg as la
    from scipy.optimize import nnls
    from scipy.sparse.linalg import splu
    rows = np.flatnonzero(live)
    lu = splu(Kff.tocsc())
    bl = Bf[rows].toarray() if hasattr(Bf, "toarray") else np.asarray(Bf[rows])
    kinv_bt = lu.solve(np.ascontiguousarray(bl.T))
    s = bl @ kinv_bt
    s = 0.5 * (s + s.T)
    u0 = lu.solve(rhs_base[free])
    q = bl @ u0 + g0[rows]
    lower = la.cholesky(s, lower=True)
    lam, _ = nnls(lower.T, -la.solve_triangular(lower, q, lower=True), maxiter=50 * len(rows))
    u = u_fixed.copy()
    u[free] = u0 + kinv_bt @ lam
    p = np.zeros(len(weight))
    p[rows] = scale * lam
    gap = (B @ u) / np.where(weight > 0, weight, 1)
    force = np.array([np.sum((p * weight)[which == k]) for k in range(len(problem.contacts))])
    return {"u": u, "pressure": p, "weight": weight, "gap": gap, "active": p > 0, "vertex": vertex,
            "contact": which, "normal_force": force, "iterations": "nnls"}


def solve_by_bodies(problem, max_iterations=200, rtol=1e-10, regularization=1e-3, inner="auto"):
    """``solve``'s answer for meshes too large to factor whole: each body's stiffness is factored on its own, and each
    active-set step's saddle system is solved by GMRES to a relative residual of ``rtol``. The preconditioner is the
    same system with a small stiffness (``regularization`` times the mean diagonal) added on the contact vertices'
    components, which lets a body held only through the contact be factored; it is solved exactly (the bodies'
    factors and the dense Schur complement of the contact rows), and GMRES removes the added stiffness from the answer.
    ``inner``: "lu" factors each body (SuperLU); "amg" solves each body by conjugate gradients to 1e-11 with a
    smoothed-aggregation AMG preconditioner (pyamg, the body's six rigid motions as its near null space); "auto"
    factors a body and falls back to "amg" where the factorization does not fit in memory. Raises when GMRES does not
    reach ``rtol`` or the active set does not settle."""
    import scipy.linalg as la
    import scipy.sparse as sp
    from scipy.sparse.linalg import LinearOperator, gmres, splu
    K = problem.stiffness().tocsr()
    n = K.shape[0]
    fixed = np.array(sorted(problem.fixed), dtype=np.int64)
    u_fixed = np.zeros(n)
    u_fixed[fixed] = [problem.fixed[d] for d in fixed]
    free = np.setdiff1d(np.arange(n), fixed)
    B, weight, vertex, which = problem.contact_rows()
    live = np.asarray(abs(B[:, free]).sum(axis=1)).ravel() > 0
    rhs_base = problem.load - K @ u_fixed
    scale = float(np.mean(np.abs(K.diagonal()))) / max(float(np.mean(weight)), 1e-300) if len(weight) else 1.0
    Kff, Bf, g0 = K[free][:, free].tocsc(), (scale * B[:, free]).tocsr(), scale * (B @ u_fixed)
    # each free dof's body, from the elements that hold it (the meshes are split at the contacts)
    dof_body = np.full(n, -1)
    for k in range(problem.basis.element_dofs.shape[0]):
        dof_body[problem.basis.element_dofs[k]] = problem.body
    body_of = dof_body[free]
    touched = np.zeros(len(free), dtype=bool)
    touched[np.unique(Bf.indices)] = True
    eps = regularization * float(np.mean(np.abs(Kff.diagonal())))
    comp = np.full(n, -1)                          # the vector element's components are interleaved
    for k in range(problem.basis.element_dofs.shape[0]):
        comp[problem.basis.element_dofs[k]] = k % 3
    blocks, used = [], []
    for b in np.unique(body_of):
        idx = np.flatnonzero(body_of == b)
        Kb = (Kff[idx][:, idx] + sp.diags(eps * touched[idx].astype(float))).tocsc()
        solver = None
        if inner in ("lu", "auto"):
            try:
                solver = splu(Kb, permc_spec="MMD_AT_PLUS_A").solve
                used.append(("lu", len(idx)))
            except (MemoryError, SystemError, RuntimeError):
                if inner == "lu":
                    raise
        if solver is None:
            solver = _amg_solver(Kb.tocsr(), problem.basis.doflocs[:, free[idx]], comp[free[idx]])
            used.append(("amg", len(idx)))
        blocks.append((idx, solver))

    def k_tilde_solve(r):
        out = np.zeros_like(r)
        for idx, solve_block in blocks:
            out[idx] = solve_block(r[idx])
        return out
    rows = np.flatnonzero(live)
    Z = np.zeros((len(free), len(weight)))
    for j in rows:
        Z[:, j] = k_tilde_solve(Bf[j].toarray().ravel())
    S = np.asarray(Bf @ Z)
    nf = len(free)
    active = live.copy()
    worst = 0.0
    for it in range(1, max_iterations + 1):
        a = np.flatnonzero(active)
        Ba = Bf[a]
        Sa = la.lu_factor(S[np.ix_(a, a)]) if len(a) else None
        Za = Z[:, a]

        def apply_a(x, Ba=Ba):
            u, p = x[:nf], x[nf:]
            return np.concatenate([Kff @ u - Ba.T @ p, Ba @ u])

        def precondition(r, Ba=Ba, Sa=Sa, Za=Za):
            u0 = k_tilde_solve(r[:nf])
            p = la.lu_solve(Sa, r[nf:] - Ba @ u0) if Sa is not None else np.zeros(0)
            return np.concatenate([u0 + Za @ p, p])
        size = nf + len(a)
        rhs = np.concatenate([rhs_base[free], -g0[a]])
        x0 = precondition(rhs)
        sol, info = gmres(LinearOperator((size, size), apply_a), rhs, x0=x0, rtol=rtol, atol=0.0, restart=60,
                          maxiter=50, M=LinearOperator((size, size), precondition))
        residual = float(np.linalg.norm(rhs - apply_a(sol)) / max(np.linalg.norm(rhs), 1e-300))
        worst = max(worst, residual)
        if info != 0 or residual > rtol:
            raise RuntimeError(f"GMRES stopped at a relative residual of {residual:.3e} (info {info})")
        u = u_fixed.copy()
        u[free] = sol[:nf]
        p = np.zeros(len(weight))
        p[a] = scale * sol[nf:]
        gap = (B @ u) / np.where(weight > 0, weight, 1)
        p_tol = 1e-10 * max(np.max(np.abs(p), initial=0.0), 1e-300)
        g_tol = 1e-10 * max(np.max(np.abs(u)), 1e-300)
        new = live & ((active & (p > -p_tol)) | (~active & (gap < -g_tol)))
        if np.array_equal(new, active):
            force = np.array([np.sum((p * weight)[which == k]) for k in range(len(problem.contacts))])
            return {"u": u, "pressure": p, "weight": weight, "gap": gap, "active": active, "vertex": vertex,
                    "contact": which, "normal_force": force, "iterations": it, "residual": worst,
                    "inner": used}
        active = new
    raise RuntimeError("the active set did not settle")


def _amg_solver(A, locs, comp, rtol=1e-11):
    """x = A^-1 b by conjugate gradients preconditioned by smoothed-aggregation AMG, the six rigid motions of the
    dofs (locations ``locs``, components ``comp``) as the near null space; raises when CG does not reach ``rtol``."""
    import pyamg
    from scipy.sparse.linalg import cg
    x, y, z = (locs - locs.mean(axis=1, keepdims=True))
    modes = np.zeros((len(comp), 6))
    for c in range(3):
        modes[comp == c, c] = 1.0
    modes[:, 3] = np.where(comp == 1, -z, np.where(comp == 2, y, 0.0))       # about x
    modes[:, 4] = np.where(comp == 0, z, np.where(comp == 2, -x, 0.0))       # about y
    modes[:, 5] = np.where(comp == 0, -y, np.where(comp == 1, x, 0.0))       # about z
    ml = pyamg.smoothed_aggregation_solver(A, B=modes, max_coarse=2000)
    M = ml.aspreconditioner(cycle="V")

    def solve(b):
        """CG restarted on the true residual (the recursive residual drifts on a body held only by the small added
        stiffness) until the true residual is within ``rtol``."""
        scale = max(np.linalg.norm(b), 1e-300)
        out = np.zeros_like(b)
        for _ in range(8):
            r = b - A @ out
            if np.linalg.norm(r) <= rtol * scale:
                return out
            step, info = cg(A, r, rtol=rtol, atol=0.0, maxiter=2000, M=M)
            if info != 0:
                break
            out = out + step
        raise RuntimeError(f"CG did not reach {rtol} (true residual {np.linalg.norm(b - A @ out) / scale:.2e})")
    return solve
