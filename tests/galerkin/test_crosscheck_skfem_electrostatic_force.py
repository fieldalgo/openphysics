# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Gate A11: nodal and total electrostatic forces against scikit-fem on the same mesh, P1 and P2."""
import numpy as np
import pytest
from scipy.constants import epsilon_0

import crosscheck
from electrostatic_force_cases import block
from galerkin.electrostatic_force import solve_electrostatic_force


@pytest.mark.parametrize("P", [1, 2])
def test_forces_match_scikit_fem_on_the_same_mesh(P):
    skfem = crosscheck.require_tool("scikit-fem")
    from skfem.models.poisson import laplace
    m, inner, outer = block(8)
    ours = solve_electrostatic_force(m, relative_permittivity=1.0, conductors={"block": (inner, 1.0)}, ground=outer,
                                     element_order=P)
    mesh = skfem.MeshTri(np.asarray(m.nodes).T, np.asarray(m.triangles).T)
    basis = skfem.Basis(mesh, skfem.ElementTriP1() if P == 1 else skfem.ElementTriP2(), intorder=4)
    order = np.arange(len(m.nodes))
    held = [np.asarray(inner), np.asarray(outer)]
    if P == 2:                                                 # match the midpoints by position
        key = {tuple(np.round(p*1024).astype(int)): k for k, p in enumerate(basis.doflocs.T)}
        mid = np.asarray(m.nodes)[ours.edges].mean(axis=1)
        order = np.array([key[tuple(np.round(p*1024).astype(int))] for p in np.concatenate([m.nodes, mid])])
        # the engine's rule: a conductor holds every edge between two of its nodes, also the diagonal that cuts
        # off a corner of the box (leaving those four midpoints free changes the nodal forces by 1e-3)
        held = [np.concatenate([h, len(m.nodes) + np.flatnonzero(np.all(np.isin(ours.edges, h), axis=1))])
                for h in held]
    on, out = (np.isin(np.arange(basis.N), order[h]) for h in held)
    u = np.where(on, 1.0, 0.0)
    u = skfem.solve(*skfem.condense(laplace.assemble(basis), x=u, D=np.flatnonzero(on | out)))

    def load(k):
        @skfem.LinearForm
        def form(v, w):
            E = w.u.grad
            return -(E[k]*(E[0]*v.grad[0] + E[1]*v.grad[1]) - 0.5*(E[0]**2 + E[1]**2)*v.grad[k])
        return form.assemble(basis, u=basis.interpolate(u))
    theirs = np.stack([load(0), load(1)], axis=1)
    f = np.asarray(ours.applied_force_per_depth)/epsilon_0
    nodal = np.max(np.abs(theirs[order] - f))/np.max(np.abs(f))
    total = np.einsum("nk,nk->k", theirs[order], ours.weight["block"])*epsilon_0/ours.force_per_depth["block"] - 1
    print(f"A11 P{P}: nodal {nodal:.2e}, total {total}")
    assert nodal <= 1e-10 and np.max(np.abs(total)) <= 1e-10
