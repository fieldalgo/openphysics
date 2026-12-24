# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The second solve of a ten-node elastic call (against the element stresses) is not made where its forces are at most
``CG_RTOL`` of the load's and the load was iterated; ``Elasticity3DResult.refinement`` says so.

The answer stays within 1e-9 of the one with the second solve; linear tetrahedra, factored systems and a larger
imbalance are solved as before, to the bit. Twenty faults put into the second solve, 1e-4 to 1e-11 of the largest
displacement on two models that make it, are all refused, as without the rule.
"""
import numpy as np
import pytest

import galerkin._elasticity3d as elastic
import galerkin._spd_solve as spd
from galerkin import Mesh3D, QuadraticMesh3D
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import box_mesh
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d

STEEL = {"youngs_modulus": 200e9, "poisson_ratio": 0.3}
FIELDS = ("displacement", "strain", "stress", "applied_force", "reaction_force", "residual_force")


def heated(cells=8):
    """A 10 mm ten-node cube held against rigid motion only and heated: free expansion."""
    mesh = QuadraticMesh3D.from_mesh(box_mesh(0.01, 0.01, 0.01, cells, cells, cells))
    x = mesh.nodes
    at = lambda *p: int(np.argmin(np.linalg.norm(x - np.array(p), axis=1)))  # noqa: E731
    o, a, b = at(0, 0, 0), at(0, 0.01, 0), at(0, 0, 0.01)
    pins = {(o, 0): 0.0, (o, 1): 0.0, (o, 2): 0.0, (a, 0): 0.0, (a, 2): 0.0, (b, 0): 0.0}
    return mesh, dict(temperature=np.full(mesh.num_nodes, 400.0), stress_free_temperature=300.0,
                      linear_expansion_coefficient=1.2e-5, prescribed_displacement=pins, **STEEL)


def always(monkeypatch):
    monkeypatch.setattr(spd.RepeatedSolve, "negligible", lambda self, b, load: False)


def test_a_negligible_imbalance_is_not_solved(monkeypatch):
    mesh, keywords = heated()
    result = solve_thermoelasticity_3d(mesh, **keywords, direct_fallback=False)
    assert result.refinement == "skipped" and not result.solver_path["factorized"]
    always(monkeypatch)
    twice = solve_thermoelasticity_3d(mesh, **keywords, direct_fallback=False)
    assert twice.refinement == "solved" and twice.solver_path["iterations"] > 1.5 * result.solver_path["iterations"]
    size = np.abs(twice.displacement).max()
    assert np.abs(result.displacement - twice.displacement).max() <= 1e-9 * size
    assert np.abs(result.stress).max() <= 1e-9 * 200e9 * 1.2e-5 * 100          # free expansion: the stress is zero


def test_an_imbalance_above_the_bound_is_solved_to_the_bit(monkeypatch):
    monkeypatch.setattr(spd.RepeatedSolve, "negligible", lambda self, b, load, real=spd.RepeatedSolve.negligible:
                        real(self, b, 1e-6 * load))
    mesh, keywords = heated()
    result = solve_thermoelasticity_3d(mesh, **keywords, direct_fallback=False)
    assert result.refinement == "solved"
    always(monkeypatch)
    twice = solve_thermoelasticity_3d(mesh, **keywords, direct_fallback=False)
    for name in FIELDS:
        assert np.asarray(getattr(result, name)).tobytes() == np.asarray(getattr(twice, name)).tobytes(), name


def test_a_factored_ten_node_solve_makes_both(monkeypatch):
    mesh, keywords = heated(4)
    assert solve_thermoelasticity_3d(mesh, **keywords).refinement == "solved"


def test_linear_tetrahedra_without_a_bond_have_no_second_solve():
    mesh = box_mesh(0.01, 0.01, 0.01, 16, 16, 16)
    face = np.flatnonzero(mesh.nodes[:, 2] <= 1e-12)
    result = solve_elasticity_3d(mesh, prescribed_displacement={(int(i), c): 0.0 for i in face for c in range(3)},
                                 traction={"z1": (1e6, 0.0, 0.0)}, **STEEL)
    assert result.refinement is None


@pytest.mark.parametrize("factor, load, small", [(1.0, 1.0, True), (1.001, 1.0, False), (1.0, 0.0, False)])
def test_the_bound_is_the_load_s_norm_times_the_iteration_s_tolerance(factor, load, small):
    n = 60
    import scipy.sparse as sp
    matrix = sp.diags_array([-np.ones(n - 1), 2.0 * np.ones(n), -np.ones(n - 1)], offsets=[-1, 0, 1], format="csc")
    solver = spd.RepeatedSolve(matrix, lambda: None, correction_limit=1e-10)
    solver.budget = 10 ** 9
    f = np.ones(n)
    imbalance = factor * spd.CG_RTOL * 0.9999 * np.ones(n)
    assert not solver.negligible(imbalance, f)                                  # nothing was iterated yet
    solver.solve(f)
    assert solver.negligible(imbalance, load * f) is small


def tube():
    """A quarter tube, radii 10 and 15 mm, under 100 MPa inside, on its symmetry planes."""
    block = box_mesh(1.0, 1.0, 1.0, 5, 12, 3)
    radius, angle = 0.01 + 0.005 * block.nodes[:, 0], 0.5 * np.pi * block.nodes[:, 1]
    nodes = np.column_stack([radius * np.cos(angle), radius * np.sin(angle), 0.003 * block.nodes[:, 2]])
    nodes[block.nodes[:, 1] == 1.0, 0] = nodes[block.nodes[:, 1] == 0.0, 1] = 0.0
    mesh = QuadraticMesh3D.from_mesh(Mesh3D(nodes, block.tets, boundary=block.boundary, tagged_faces=block.tagged_faces))
    held = {(int(i), c): 0.0 for c, tag in ((1, "y0"), (0, "y1"), (2, "z0")) for i in np.unique(mesh.tagged_faces[tag])}
    return mesh, dict(prescribed_displacement=held, traction={"x0": lambda x, n: -1e8 * n})


def cantilever():
    mesh = QuadraticMesh3D.from_mesh(box_mesh(0.01, 0.001, 0.001, 20, 2, 2))
    held = {(int(i), c): 0.0 for i in np.unique(mesh.tagged_faces["x0"]) for c in range(3)}
    return mesh, dict(prescribed_displacement=held, traction={"x1": (0.0, 0.0, 1e6)})


@pytest.mark.parametrize("model, preconditioner", [(tube, "diagonal"), (cantilever, "amg")])
def test_faults_in_the_second_solve_are_refused(model, preconditioner, monkeypatch):
    """The conjugate gradients of the second solve return, beside their answer, the load's own solution times a small
    number: at every call, or at the first with later corrections that say nothing is left to correct. The residual check
    (RESIDUAL_LIMIT) is what refuses the small ones: without it those of 1e-8 and less are accepted."""
    if preconditioner == "amg":
        pytest.importorskip("pyamg")
    monkeypatch.setattr(spd, "ITERATIVE_ABOVE", 1)
    monkeypatch.setattr(elastic, "REACH_LIMIT", 1e9)                             # the cantilever is iterated too
    mesh, keywords = model()
    keywords.update(STEEL, preconditioner=preconditioner, direct_fallback=False)
    whole, inner = spd.pcg, spd._iterate
    seen, fault = [], [None]

    def iterate(matrix, b, *args, **options):
        shift = spd.exponent(float(matrix.diagonal().max())) - spd.exponent(float(np.abs(b).max()))
        seen.append(dict(calls=0, scale=2.0 ** shift))
        x = inner(matrix, b, *args, **options)
        seen[-1]["solution"] = x
        return x

    def pcg(matrix, diagonal, b, maxiter, *args, **options):
        x, converged, iterations = whole(matrix, diagonal, b, maxiter, *args, **options)
        if fault[0] is None or len(seen) != 2:
            return x, converged, iterations
        size, hidden = fault[0]
        seen[1]["calls"] += 1
        if hidden and seen[1]["calls"] > 1:
            return 1e-30 * x, True, iterations
        return x + size * seen[0]["solution"] * seen[1]["scale"], converged, iterations

    monkeypatch.setattr(spd, "_iterate", iterate)
    monkeypatch.setattr(spd, "pcg", pcg)
    assert solve_elasticity_3d(mesh, **keywords).refinement == "solved"
    accepted = []
    for hidden in (False, True):
        for size in (1e-4, 1e-6, 1e-8, 1e-9, 1e-11):
            seen.clear()
            fault[0] = (size, hidden)
            try:
                solve_elasticity_3d(mesh, **keywords)
                accepted.append((size, hidden))
            except ValueError as refusal:
                assert "was not solved" in str(refusal)
            assert seen[1]["calls"] >= 1                                       # the fault was put in
    assert not accepted
