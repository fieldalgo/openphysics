# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Mesh convergence of the anisotropic 3D solves against refsol, and their iterative path.

Criteria A7 (linear tetrahedra), A8, A9, A10 and A12, registered before the implementation. The registered
ladders run with OPENPHYSICS_ANISOTROPIC_FULL=1; the default run takes shorter ones with the same limits."""
import os

import numpy as np
import pytest

from anisotropic_elasticity3d_cases import ALPHA, CARBON, TRICLINIC, halves, on_faces, prescribe, six, turn
from galerkin import QuadraticMesh3D, _elasticity3d, _spd_solve, box_mesh
from galerkin._quadratic_bulk3d import tet10_basis
from galerkin.anisotropic_material import (orthotropic_elasticity_tensor, rotate_elasticity_tensor,
                                           rotate_expansion_tensor)
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
from refsol import anisotropic_elasticity as ref

FULL = os.environ.get("OPENPHYSICS_ANISOTROPIC_FULL") == "1"


def tet_rule(n):
    """Collapsed Gauss rule: barycentric points (Q, 4) and weights that sum to 1."""
    g, w = np.polynomial.legendre.leggauss(n)
    g, w = (g + 1) / 2, w / 2
    a, b, c = (v.ravel() for v in np.meshgrid(g, g, g, indexing="ij"))
    wa, wb, wc = (v.ravel() for v in np.meshgrid(w, w, w, indexing="ij"))
    x = np.column_stack([a, (1 - a) * b, (1 - a) * (1 - b) * c])
    return np.column_stack([1 - x.sum(axis=1), x]), 6 * wa * wb * wc * (1 - a)**2 * (1 - b)


def errors(mesh, displacement, field, points=5):
    """Relative L2 and H1-seminorm errors by quadrature."""
    linear = mesh.linear_mesh if isinstance(mesh, QuadraticMesh3D) else mesh
    bary, weights = tet_rule(points)
    corners = linear.nodes[linear.tets]
    edges = corners[:, 1:] - corners[:, :1]
    volume = np.linalg.det(edges) / 6
    inner = np.linalg.inv(edges).transpose(0, 2, 1)
    gradient = np.concatenate([-inner.sum(axis=1, keepdims=True), inner], axis=1)
    if linear is mesh:
        shape, slope = bary, np.broadcast_to(np.eye(4), (len(bary), 4, 4))
    else:
        shape, slope = tet10_basis(bary)
    nodal = displacement[mesh.tets]
    sums = np.zeros(4)
    for q, weight in enumerate(weights):
        exact = field(np.einsum("a,tad->td", bary[q], corners))
        value = np.einsum("a,tad->td", shape[q], nodal)
        slopes = np.einsum("tai,ak,tkj->tij", nodal, slope[q], gradient, optimize=True)
        for i, (got, want) in enumerate(((value, exact.displacement), (slopes, exact.displacement_gradient))):
            axes = tuple(range(1, want.ndim))
            sums[i] += weight * volume @ ((got - want)**2).sum(axis=axes)
            sums[i + 2] += weight * volume @ (want**2).sum(axis=axes)
    return np.sqrt(sums[:2] / sums[2:])


def ladder(field, order, cells):
    """(L, 2) L2 and H1 errors; displacement given on five faces, traction on x1."""
    rows = []
    for n in cells:
        mesh = box_mesh(1., 1., 1., n, n, n)
        mesh = mesh if order == 1 else QuadraticMesh3D.from_mesh(mesh)
        held = prescribe(on_faces(mesh, "x0", "y0", "y1", "z0", "z1"), field(mesh.nodes).displacement)
        result = solve_elasticity_3d(mesh, elasticity_tensor=TRICLINIC, prescribed_displacement=held, traction={
            "x1": lambda x, n: np.einsum("nij,nj->ni", field(x).stress, n)})
        rows.append(errors(mesh, result.displacement, field))
    return np.array(rows)


def rates(rows, cells):
    return np.log(rows[-2] / rows[-1]) / np.log(cells[-1] / cells[-2])


def test_a7_pure_bending_on_linear_tetrahedra():
    field = lambda x: ref.pure_bending(x - .5, elasticity_tensor=TRICLINIC, stress=(4e6, -3e6), length=1.)
    cells = (6, 12, 24) if FULL else (6, 12)
    rows = ladder(field, 1, cells)
    print("A7 P1", cells, rows.tolist(), rates(rows, cells))
    assert rates(rows, cells)[0] >= 1.8


@pytest.mark.parametrize("order, full, short, limits", [(1, (6, 12, 24), (6, 12), (1.8, .9)),
                                                         (2, (3, 6, 12), (3, 6), (2.7, 1.8))])
def test_a8_stroh_field(order, full, short, limits):
    field = lambda x: ref.stroh_exponential(x - .5, elasticity_tensor=TRICLINIC, length=.8, displacement=1e-3)
    cells = full if FULL else short
    rows = ladder(field, order, cells)
    print(f"A8 P{order}", cells, rows.tolist(), rates(rows, cells))
    assert np.all(rates(rows, cells) >= limits)


def tube_error(radial):
    """Largest error of the nodal radial displacement over the largest exact one, quarter tube."""
    around = 3 * radial // 2
    box = box_mesh(1., 1., 1 / radial, radial, around, 1)
    s, t, z = box.nodes.T
    radius, angle = 1 + s, t * np.pi / 2
    mesh = Mesh3D(np.column_stack([radius * np.cos(angle), radius * np.sin(angle), z]), box.tets,
                  tagged_faces=box.tagged_faces)
    material = orthotropic_elasticity_tensor(youngs_modulus=(10e9, 40e9, 12e9), poisson_ratio=(.075, .25, .3),
                                             shear_modulus=(4e9, 3.5e9, 4.5e9))
    centres = mesh.nodes[mesh.tets].mean(axis=1)
    around_z = np.arctan2(centres[:, 1], centres[:, 0])
    tensors = np.array([rotate_elasticity_tensor(elasticity_tensor=material, orientation=turn([0, 0, 1], a)) for a in around_z])
    held = {(int(i), 1): 0. for i in on_faces(mesh, "y0")}
    held |= {(int(i), 0): 0. for i in on_faces(mesh, "y1")}
    held |= {(int(i), 2): 0. for i in range(mesh.num_nodes)}
    result = solve_elasticity_3d(mesh, elasticity_tensor=tensors, prescribed_displacement=held,
                                 traction={"x0": lambda x, n: -1e6 * n})
    exact = ref.orthotropic_tube(mesh.nodes, elasticity_tensor=material, radius=(1, 2), gauge_pressure=(1e6, 0))
    outward = mesh.nodes * [1, 1, 0] / radius[:, None]
    got, want = (np.einsum("ni,ni->n", u, outward) for u in (result.displacement, exact.displacement))
    return np.abs(got - want).max() / np.abs(want).max()


def test_a9_cylindrically_orthotropic_tube():
    cells = (8, 16, 32) if FULL else (6, 12, 24)
    values = [tube_error(n) for n in cells]
    rate = np.log2(values[-2] / values[-1])
    print("A9", cells, values, rate)
    assert values[0] > values[1] > values[2]
    assert values[-1] <= .01
    assert rate >= 1.6


def warpage(cells):
    """Curvatures (x, y) of a free [0/90] laminate, 40 mm square and 2 mm thick, over its central half."""
    side, ply = 40e-3, 1e-3
    quarter = halves(box_mesh(side / 2, side / 2, 2 * ply, cells, cells, 2))
    mesh = QuadraticMesh3D.from_mesh(quarter)
    lower = orthotropic_elasticity_tensor(**CARBON)
    expansion = np.array([.5e-6, 30e-6, 30e-6, 0, 0, 0])
    quarter_turn = turn([0, 0, 1], np.pi / 2)
    held = {(int(i), 0): 0. for i in on_faces(mesh, "x0")} | {(int(i), 1): 0. for i in on_faces(mesh, "y0")}
    held[(int(np.argmin(np.linalg.norm(mesh.nodes, axis=1))), 2)] = 0.
    result = solve_thermoelasticity_3d(
        mesh, elasticity_tensor={"a": lower, "b": rotate_elasticity_tensor(elasticity_tensor=lower, orientation=quarter_turn)},
        linear_expansion_coefficient={"a": expansion, "b": rotate_expansion_tensor(linear_expansion_coefficient=expansion, orientation=quarter_turn)},
        temperature=np.full(mesh.num_nodes, 293.), stress_free_temperature=393., prescribed_displacement=held)
    x, y, z = mesh.nodes.T
    centre = (np.abs(z - ply) < 1e-9) & (x <= side / 4 + 1e-9) & (y <= side / 4 + 1e-9)
    basis = np.column_stack([np.ones(centre.sum()), x[centre]**2 / 2, y[centre]**2 / 2])
    fit = np.linalg.lstsq(basis / np.abs(basis).max(axis=0), result.displacement[centre, 2], rcond=None)[0]
    return -(fit / np.abs(basis).max(axis=0))[1:]          # strain = strain_0 + z * curvature


def test_a10_warpage_of_a_cross_ply_laminate():
    curvature = warpage(12 if FULL else 6)
    print("A10", curvature, curvature / [-1.257569717, 1.257569717] - 1)
    np.testing.assert_allclose(curvature, [-1.257569717, 1.257569717], rtol=.01)


def test_a12_iteration_amg_and_factorization_agree(monkeypatch):
    mesh = box_mesh(1., 1., 1., 15, 15, 15)
    held = prescribe(on_faces(mesh, "z0"), 0 * mesh.nodes)
    systems = []

    class Recorded(_spd_solve.RepeatedSolve):
        def __init__(self, *arguments, **options):
            super().__init__(*arguments, **options)
            systems.append(self)
    monkeypatch.setattr(_spd_solve, "RepeatedSolve", Recorded)

    def solve(**options):
        return solve_thermoelasticity_3d(
            mesh, elasticity_tensor=TRICLINIC, linear_expansion_coefficient=six(ALPHA),
            temperature=300 + 40 * mesh.nodes[:, 0], stress_free_temperature=293., prescribed_displacement=held,
            body_force_density=(1e5, 2e5, -3e5), traction={"z1": (1e6, -2e6, 3e6)}, **options)
    pytest.importorskip("pyamg")
    results = [solve(), solve(preconditioner="amg")]
    monkeypatch.setattr(_elasticity3d, "_REACH_LIMIT", 0.)
    direct = solve()
    assert len(systems) == 2                                    # the last solve was factored at construction
    for result, system in zip(results, systems):
        print("A12", system.unknowns, system.last, system.factorizations)
        assert (system.iterated, system.factorizations) == (1, 0)
        for name in ("displacement", "stress"):
            exact = getattr(direct, name)
            assert np.abs(getattr(result, name) - exact).max() <= 1e-9 * np.abs(exact).max()
