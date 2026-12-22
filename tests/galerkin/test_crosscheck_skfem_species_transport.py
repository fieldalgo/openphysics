# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""V9 of the 2D reacting-species verification: scikit-fem, live, the same discretization.

Steady A + B <=> C with mass-action rates on a perturbed rectangle mesh, advected by a callback velocity, with
mass transfer of A on the left, a surface reaction C -> A on the top and every species prescribed on the right;
with and without SUPG. The scikit-fem side writes the forms here, with the quadrature passed explicitly (edge
midpoints in each triangle, 3-point Gauss on edges), computes SUPG's tau from the registered formula, and runs
its own Newton. Ours is polished to a scaled residual of 1e-12 by at most three Newton steps through
species_transport_residual (amendment 1, A5).
"""
import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

from crosscheck import require_tool
from galerkin import species_transport as st
from galerkin.mesh import Mesh, rectangle_mesh

D = {"A": 0.02, "B": 0.03, "C": 0.015}
KF, KR, KM, CBULK, KS = 2.0, 0.5, 0.4, 1.2, 0.3
RIGHT = {"A": 1.0, "B": 0.8, "C": 0.1}


def velocity(x, y):
    return np.stack([0.4 + 0.2 * y, 0.1 * np.sin(np.pi * x)], -1)


def _mesh():
    base = rectangle_mesh(1.0, 1.0, 12, 10)
    nodes = base.nodes.copy()
    interior = np.ones(len(nodes), dtype=bool)
    for tag_nodes in base.boundary.values():
        interior[np.asarray(tag_nodes)] = False
    rng = np.random.default_rng(7)
    nodes[interior] += rng.uniform(-0.2, 0.2, (interior.sum(), 2)) * np.array([1 / 12, 1 / 10])
    return Mesh(nodes, base.triangles, base.boundary, boundary_edges=base.boundary_edges)


def _ours(mesh, stabilization):
    kwargs = dict(species=[st.DilutedSpecies(name=n, diffusion_coefficient=d) for n, d in D.items()],
                  reactions=[st.MassActionReaction(stoichiometry={"A": -1, "B": -1, "C": 1}, forward_rate_constant=KF,
                                                   reverse_rate_constant=KR, forward_orders={"A": 1, "B": 1},
                                                   reverse_orders={"C": 1})],
                  advection_velocity=velocity, prescribed_concentration={"right": dict(RIGHT)},
                  mass_transfer={"left": {"A": st.MassTransfer(mass_transfer_coefficient=KM, bulk_concentration=CBULK)}},
                  surface_reactions={"top": [st.MassActionReaction(stoichiometry={"C": -1, "A": 1},
                                                                   forward_rate_constant=KS, forward_orders={"C": 1})]},
                  stabilization=stabilization)
    result = st.solve_species_transport(mesh, **kwargs)
    N = mesh.nodes.shape[0]
    c = np.concatenate([result.concentration[n] for n in D])
    for _ in range(3):                                                    # A5: polish to 1e-12
        F, J, free = st.species_transport_residual(mesh, concentration={n: c[i * N:(i + 1) * N] for i, n in enumerate(D)},
                                                   **kwargs)
        scale = abs(J) @ np.abs(c)
        rel = max(np.abs(F[free][(free >= i * N) & (free < (i + 1) * N)]).max()
                  / scale[free][(free >= i * N) & (free < (i + 1) * N)].max() for i in range(3))
        if rel <= 1e-12:
            break
        c[free] += spsolve(J[free][:, free].tocsc(), -F[free])
    return c, rel


def _reference(mesh, stabilization):
    sk = require_tool("scikit-fem")
    from skfem.helpers import dot, grad
    m = sk.MeshTri(mesh.nodes.T.copy(), mesh.triangles.T.copy())
    e = sk.ElementTriP1()
    quad = (np.array([[0.5, 0.5, 0.0], [0.0, 0.5, 0.5]]), np.full(3, 1 / 6))
    basis = sk.Basis(m, e, quadrature=quad)
    s = np.sqrt(0.15)
    fquad = (np.array([[0.5 - s, 0.5, 0.5 + s]]), np.array([5.0, 8.0, 5.0]) / 18.0)
    edges = {tag: m.facets_satisfying(fn) for tag, fn in (("left", lambda x: np.isclose(x[0], 0.0)),
                                                         ("top", lambda x: np.isclose(x[1], 1.0)))}
    left = sk.FacetBasis(m, e, facets=edges["left"], quadrature=fquad)
    top = sk.FacetBasis(m, e, facets=edges["top"], quadrature=fquad)
    N = m.p.shape[1]
    names = list(D)
    right = m.nodes_satisfying(lambda x: np.isclose(x[0], 1.0))
    # SUPG pieces per element: centroid velocity, streamline length
    pts = m.p[:, m.t]                                                     # (2, 3, T)
    cen = pts.mean(axis=1)
    uK = velocity(cen[0], cen[1])                                         # (T, 2)
    speed = np.linalg.norm(uK, axis=1)
    p = np.transpose(pts, (2, 1, 0))                                      # (T, 3, 2)
    d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    det = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
    g1 = np.stack([d2[:, 1], -d2[:, 0]], -1) / det[:, None]
    g2 = np.stack([-d1[:, 1], d1[:, 0]], -1) / det[:, None]
    G = np.stack([-(g1 + g2), g1, g2], axis=1)
    hK = 2 * speed / np.abs(np.einsum("tai,ti->ta", G, uK)).sum(axis=1)

    def taus(c):
        if stabilization == "none":
            return {n: np.zeros(m.t.shape[1]) for n in names}
        cc = {n: c[i * N:(i + 1) * N][m.t].mean(axis=0) for i, n in enumerate(names)}
        sigma = {"A": KF * np.abs(cc["B"]), "B": KF * np.abs(cc["A"]), "C": np.full_like(cc["A"], KR)}
        out = {}
        for n in names:
            pe = speed * hK / (2 * D[n])
            xi = np.where(pe < 1e-3, pe / 3 - pe ** 3 / 45, 1 / np.tanh(pe) - 1 / pe)
            tadv = hK / (2 * speed) * xi
            out[n] = (tadv ** -2.0 + sigma[n] ** 2) ** -0.5
        return out

    nu = {"A": -1.0, "B": -1.0, "C": 1.0}

    def system(c, tau):
        fields = {n: basis.interpolate(c[i * N:(i + 1) * N]) for i, n in enumerate(names)}
        tfields = {n: top.interpolate(c[i * N:(i + 1) * N]) for i, n in enumerate(names)}
        lfields = {n: left.interpolate(c[i * N:(i + 1) * N]) for i, n in enumerate(names)}
        F = np.zeros(3 * N)
        blocks = [[None] * 3 for _ in range(3)]
        for i, n in enumerate(names):
            tau_q = tau[n][:, None]

            @sk.LinearForm
            def res(v, w):
                u = velocity(w.x[0], w.x[1])
                ug = u[..., 0] * w.c.grad[0] + u[..., 1] * w.c.grad[1]
                r = KF * w.a * w.b - KR * w.cc
                supg = w.tau * (w.uk0 * v.grad[0] + w.uk1 * v.grad[1])
                return D[n] * dot(w.c.grad, grad(v)) + ug * v - nu[n] * r * v + supg * (ug - nu[n] * r)
            uk = (np.repeat(uK[:, 0][:, None], 3, 1), np.repeat(uK[:, 1][:, None], 3, 1))
            F[i * N:(i + 1) * N] = res.assemble(basis, c=fields[n], a=fields["A"], b=fields["B"], cc=fields["C"],
                                                tau=np.repeat(tau_q, 3, 1), uk0=uk[0], uk1=uk[1])
            for k, nk in enumerate(names):
                dr = {"A": KF * fields["B"], "B": KF * fields["A"], "C": -KR + 0 * fields["A"]}[nk]

                @sk.BilinearForm
                def jac(du, v, w):
                    u = velocity(w.x[0], w.x[1])
                    supg = w.tau * (w.uk0 * v.grad[0] + w.uk1 * v.grad[1])
                    out = -nu[n] * w.dr * du * v - supg * nu[n] * w.dr * du
                    if w.same:
                        ug = u[..., 0] * du.grad[0] + u[..., 1] * du.grad[1]
                        out = out + D[n] * dot(grad(du), grad(v)) + ug * v + supg * ug
                    return out
                blocks[i][k] = jac.assemble(basis, dr=dr, tau=np.repeat(tau_q, 3, 1), uk0=uk[0], uk1=uk[1],
                                            same=(i == k))
        # mass transfer of A on the left: -int km (cb - c) v
        @sk.LinearForm
        def transfer(v, w):
            return -KM * (CBULK - w.c) * v
        F[0:N] += transfer.assemble(left, c=lfields["A"])
        blocks[0][0] = blocks[0][0] + sk.BilinearForm(lambda du, v, w: KM * du * v).assemble(left)
        # surface reaction C -> A on the top, rate ks c_C: A gains, C loses
        F[0:N] += sk.LinearForm(lambda v, w: -KS * w.c * v).assemble(top, c=tfields["C"])
        F[2 * N:3 * N] += sk.LinearForm(lambda v, w: KS * w.c * v).assemble(top, c=tfields["C"])
        blocks[0][2] = blocks[0][2] + sk.BilinearForm(lambda du, v, w: -KS * du * v).assemble(top)
        blocks[2][2] = blocks[2][2] + sk.BilinearForm(lambda du, v, w: KS * du * v).assemble(top)
        return F, sp.bmat(blocks).tocsr()

    fixed = np.concatenate([i * N + right for i in range(3)])
    free = np.setdiff1d(np.arange(3 * N), fixed)
    c = np.zeros(3 * N)
    for i, n in enumerate(names):
        c[i * N + right] = RIGHT[n]
    for iteration in range(30):
        tau = taus(c)
        F, J = system(c, tau)
        rel = max(np.abs(F[free][(free >= i * N) & (free < (i + 1) * N)]).max()
                  / (abs(J) @ np.abs(c))[free][(free >= i * N) & (free < (i + 1) * N)].max() for i in range(3))
        if rel <= 1e-12:
            break
        c[free] += spsolve(J[free][:, free].tocsc(), -F[free])
    return c, rel, iteration


# The velocity enters through a side with a given flux (no inlet value): the warning is expected, and this case
# converges (test_natural_inflow_is_named checks the warning itself).
@pytest.mark.filterwarnings("ignore::galerkin.species_transport.InflowWithoutInletValueWarning")
@pytest.mark.parametrize("stabilization", ["none", "supg"])
def test_v9_same_discretization_as_scikit_fem(stabilization):
    mesh = _mesh()
    ours, ours_rel = _ours(mesh, stabilization)
    theirs, theirs_rel, iterations = _reference(mesh, stabilization)
    N = mesh.nodes.shape[0]
    diffs = {n: float(np.abs(ours[i * N:(i + 1) * N] - theirs[i * N:(i + 1) * N]).max()
                      / np.abs(theirs[i * N:(i + 1) * N]).max()) for i, n in enumerate(D)}
    print(f"\nV9 {stabilization}: max |dc|/max|c| {diffs}; scaled residuals ours {ours_rel:.1e}, "
          f"scikit-fem {theirs_rel:.1e} after {iterations} Newton steps")
    assert ours_rel <= 1e-12 and theirs_rel <= 1e-12
    assert max(diffs.values()) <= 1e-9
