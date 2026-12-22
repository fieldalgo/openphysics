# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The frame assembly (one COO build of local matrices, element matrices shared by identical members, one dense
local map per member) against sums written here member by member with the sparse maps ``_Model.gather``:
- every stiffness, mass and geometric matrix the solves assemble equals Σ Tᵀ k T within 1e-14;
- a sparse-path grid is in equilibrium node by node, with the element matrices rather than the assembled K, and its
  reactions balance its loads;
- identical members share their element matrices.
The first two are shown to fail when one member's contribution is left out of the assembly."""

import sys
from pathlib import Path

import galerkin.frame3d as new
import numpy as np
import pytest
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).parent))
from test_frame3d import balance, space_frame, three_hinged_portal
from test_frame3d_loads import _scaled_frame

E, NU, RHO = 210e9, 0.3, 7850.0
G = E / (2 * (1 + NU))


def chain(n, length=3.0, sec=None):
    sec = sec or new.rectangle_section(width=0.1, height=0.3, poisson_ratio=NU)
    nodes = np.array([[length * i / n, 0.0, 0.0] for i in range(n + 1)])
    members = [new.Member(i, i + 1, section=sec, youngs_modulus=E, shear_modulus=G, mass_density=RHO,
                          linear_expansion_coefficient=1.2e-5, orientation=(0.0, 1.0, 0.0)) for i in range(n)]
    return nodes, members


def grid(n, levels):
    sec = new.rectangle_section(width=0.2, height=0.3, poisson_ratio=NU)
    nodes, idx, members = [], {}, []
    for k in range(levels + 1):
        for i in range(n + 1):
            for j in range(n + 1):
                idx[(i, j, k)] = len(nodes)
                nodes.append((4.0 * i, 4.6 * j, 3.5 * k))       # unequal spans: no repeated frequencies
    for (i, j, k), a in idx.items():
        if k < levels:
            members.append(new.Member(a, idx[(i, j, k + 1)], section=sec, youngs_modulus=E, shear_modulus=G,
                                      mass_density=RHO, orientation=(1, 0, 0)))
        if k > 0 and i < n:
            members.append(new.Member(a, idx[(i + 1, j, k)], section=sec, youngs_modulus=E, shear_modulus=G,
                                      mass_density=RHO, orientation=(0, 0, 1)))
        if k > 0 and j < n:
            members.append(new.Member(a, idx[(i, j + 1, k)], section=sec, youngs_modulus=E, shear_modulus=G,
                                      mass_density=RHO, orientation=(0, 0, 1)))
    held = {idx[(i, j, 0)]: "clamped" for i in range(n + 1) for j in range(n + 1)}
    return np.array(nodes, float), members, held


def cases():
    nodes, members, held, force, moment, q, dt = space_frame()
    yield "space frame", "static", nodes, members, {"held": held, "force": force, "moment": moment, "line_force_density": q,
                                                         "temperature_change": dt,
                                                         "temperature_gradient": {0: (30.0, -20.0), 6: (10.0, 5.0)}}
    nodes, members, held, force = three_hinged_portal()
    yield "three-hinged portal", "static", nodes, members, {"held": held, "force": force}
    nodes, members = chain(8)
    yield "loads inside members and springs", "static", nodes, members, {
        "held": {0: ("ux", "uy", "uz", "rx", "rz")}, "springs": {0: {"ry": 3e7}, 8: {"uz": 4e6}},
        "point_forces": {2: [(0.1, (0.0, 1e3, -5e3))]}, "point_moments": {5: [(0.2, (300.0, 1e3, 0.0))]},
        "line_loads": {3: [(0.05, 0.3, (0.0, 0.0, -2e3), (1e3, 0.0, -6e3))]},
        "line_force_density": {6: [(0.0, 0.0, -1e3), (0.0, 0.0, 0.0)]}}
    nodes, members, tip = _scaled_frame(1.0)
    yield "frame on springs", "static", nodes, members, {
        "springs": {0: {c: 1e-2 * E for c in ("ux", "uy", "uz", "rx", "ry", "rz")}}, "force": {tip: (3e4, -5e4, -1e5)}}
    nodes, members = chain(32, length=10.0, sec=new.rectangle_section(width=0.05, height=0.05, poisson_ratio=NU))
    yield "beam modes", "modes", nodes, members, {"held": {0: ("ux", "uy", "uz", "rx"), 32: ("uy", "uz")},
                                                      "mode_count": 4}
    nodes = np.array([[0.0, 0.0, 10.0 * i / 32] for i in range(33)])
    sec = new.rectangle_section(width=0.05, height=0.05, poisson_ratio=NU)
    members = [new.Member(i, i + 1, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(1.0, 0.0, 0.0))
               for i in range(32)]
    yield "column buckling", "buckling", nodes, members, {"held": {0: ("ux", "uy", "uz", "rz"), 32: ("ux", "uy")},
                                                              "force": {32: (0.0, 0.0, -1e3)}, "mode_count": 2}
    nodes, members, held = grid(9, 6)
    yield "space grid (sparse path)", "static", nodes, members, {
        "held": held, "line_force_density": {i: (0.0, 0.0, -5e3) for i, m in enumerate(members) if m.orientation == (0, 0, 1)}}
    yield "space grid modes (sparse path)", "modes", nodes, members, {"held": held, "mode_count": 4}


CASES = list(cases())
SOLVE = {"static": new.solve_frame_3d, "modes": new.solve_frame_modes_3d, "buckling": new.solve_frame_buckling_3d}


def by_members(model, matrices):
    """Σ T_iᵀ k_i T_i, member by member, with the sparse maps."""
    out = sp.csr_matrix((model.size, model.size))
    for i, k in enumerate(matrices):
        if k is not None:
            t = model.gather(i)
            out = out + t.T @ sp.csr_matrix(k) @ t
    return out


def recorded(monkeypatch, drop=None):
    """Every (model, local matrices, assembled matrix) of the solves; ``drop`` leaves one member out (injection)."""
    calls = []
    assemble = new._Model.assemble_local

    def spy(model, matrices):
        matrices = list(matrices)
        given = [None if i == drop else k for i, k in enumerate(matrices)] if drop is not None else matrices
        out = assemble(model, given)
        calls.append((model, matrices, out))
        return out

    monkeypatch.setattr(new._Model, "assemble_local", spy)
    return calls


def assembly_error(calls):
    worst = 0.0
    for model, matrices, out in calls:
        ref = by_members(model, matrices)
        scale = abs(ref).max() or 1.0
        worst = max(worst, abs(out - ref).max() / scale)
    return worst


@pytest.mark.parametrize("case", CASES, ids=[c[0] for c in CASES])
def test_assembled_matrices_equal_the_member_by_member_sum(case, monkeypatch):
    _, study, nodes, members, kw = case
    calls = recorded(monkeypatch)
    SOLVE[study](nodes, members, **kw)
    assert len(calls) >= {"static": 1, "modes": 2, "buckling": 2}[study]     # K; K and M; K and K_G
    assert assembly_error(calls) <= 1e-14
    if "sparse" in case[0]:
        assert calls[0][0].size > 3000                                  # the sparse factorization was exercised


def test_injection_a_member_left_out_of_the_assembly_is_caught(monkeypatch):
    _, study, nodes, members, kw = next(c for c in CASES if c[0] == "space grid (sparse path)")
    calls = recorded(monkeypatch, drop=len(members) // 2)        # a redundant frame stays solvable without it
    SOLVE[study](nodes, members, **kw)
    assert assembly_error(calls) > 1e-3


def grid_equilibrium(nodes, members, held, q):
    """Largest nodal residual (Σ T_iᵀ (k_i T_i u - f_i), free unknowns, over the largest member load) and the
    reaction balance of the grid."""
    r = new.solve_frame_3d(nodes, members, held=held, line_force_density=q)
    model = new._Model(nodes, members)
    u = np.zeros(model.size)
    for a in range(model.n):
        for c in range(6):
            if model.dof[a, c] >= 0:
                u[model.dof[a, c]] = (r.displacement if c < 3 else r.rotation)[a, c % 3]
    loads = new._Loads(model, None, None, q, "global", None, None, None, None, None, "global")
    residual = np.zeros(model.size)
    scale = 0.0
    for i in range(len(members)):
        t = model.gather(i)
        fe = loads.member_vector(model, i)
        residual += t.T @ (model.elements[i][0] @ (t @ u) - fe)
        scale = max(scale, float(np.max(np.abs(fe))))
    free = np.ones(model.size, bool)
    for a, how in held.items():
        assert how == "clamped"
        free[model.dof[a]] = False
    f, m = balance(nodes, r, [(nodes[members[i].start], nodes[members[i].end], np.asarray(q[i])) for i in q])
    total = sum(np.asarray(v) * model.lengths[i] for i, v in q.items())
    return (float(np.max(np.abs(residual[free]))) / scale, float(np.max(np.abs(f))) / np.max(np.abs(total)),
            float(np.max(np.abs(m))) / (np.max(np.abs(total)) * np.max(np.abs(nodes))), r, model, residual, free)


def test_sparse_grid_is_in_equilibrium_node_by_node(monkeypatch):
    nodes, members, held = grid(9, 6)
    q = {i: (0.0, 0.0, -5e3) for i, m in enumerate(members) if m.orientation == (0, 0, 1)}
    nodal, force, moment, r, model, residual, _ = grid_equilibrium(nodes, members, held, q)
    assert model.size > 3000
    assert nodal <= 1e-11
    assert force <= 1e-12 and moment <= 1e-12
    for a in held:                                                      # the reactions are the nodal residuals
        assert np.allclose(residual[model.dof[a, :3]], r.reaction_force[a], rtol=0, atol=1e-9 * abs(r.reaction_force).max())


def test_injection_a_member_left_out_breaks_the_grid_equilibrium(monkeypatch):
    nodes, members, held = grid(9, 6)
    q = {i: (0.0, 0.0, -5e3) for i, m in enumerate(members) if m.orientation == (0, 0, 1)}
    recorded(monkeypatch, drop=len(members) // 2)
    nodal, force, moment = grid_equilibrium(nodes, members, held, q)[:3]
    assert nodal > 1e-3
    assert force <= 1e-12 and moment <= 1e-12        # the reactions balance the loads for any K: not a check of K


def test_identical_members_share_their_element_matrices():
    nodes, members = chain(4, length=2.0)                     # parts of exactly 0.5 m
    model = new._Model(nodes, members)
    assert all(e is model.elements[0] for e in model.elements)
