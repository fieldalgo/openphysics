# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shortened linear solves of large problems: each is taken, and gives the solution of a fresh factorization.

A solver reaches these from a size on that a quick test does not have, so the size is lowered here. A Richards solve and a topology
loop iterate on what they solve, so their final answers hide a loose linear solve: every single solve is compared instead."""
import warnings

import numpy as np
import pytest
from scipy.sparse.linalg import splu

import galerkin.electrostatics3d as electrostatics3d
import galerkin.richards as richards
from galerkin import _elimination, _topology, _waveguide_kernels
from galerkin.core import solve as core_solve
from galerkin.mesh import rectangle_mesh
from galerkin.mesh3d import box_mesh
from galerkin.topology_optimization3d import optimize_compliance_3d

SAND = richards.VanGenuchtenMualem(residual_water_content=0.045, saturated_water_content=0.43, van_genuchten_alpha=14.5,
                                   van_genuchten_exponent=2.68, saturated_hydraulic_conductivity=8.25e-5)
LOAM = richards.VanGenuchtenMualem(residual_water_content=0.078, saturated_water_content=0.43, van_genuchten_alpha=3.6,
                                   van_genuchten_exponent=1.56, saturated_hydraulic_conductivity=2.9e-6)


def test_richards_solves_with_an_earlier_factor_as_with_a_new_one(monkeypatch):
    original, solves, differences = richards._Problem.solve, [], []

    def compared(self, A, rhs):
        before = self.factored
        x = original(self, A, rhs)
        solves.append(self.factored == before)
        exact = splu(A).solve(rhs)
        differences.append(np.max(np.abs(x - exact)) / np.max(np.abs(exact)))
        return x
    monkeypatch.setattr(richards, "ORDERED_FROM", 100)
    monkeypatch.setattr(richards, "DISSECTED_FROM", 3)
    monkeypatch.setattr(richards._Problem, "solve", compared)
    richards.solve_richards(rectangle_mesh(0.5, 1.0, 8, 24), soil=LOAM, gravity_direction=(0, -1),
                            time=np.linspace(0.0, 3600.0, 9), initial_pressure_head=-1.0, prescribed_pressure_head={"top": -0.1})
    reused = sum(solves)
    print(f"{reused} of {len(solves)} solves with an earlier factor, largest difference {max(differences):.1e}")
    assert reused >= len(solves) // 2 and len(solves) - reused >= 1
    assert max(differences) <= 1e-12


def test_a_run_whose_iterates_overflow_and_are_halved_warns_of_no_division(monkeypatch):
    # the step of this wetting runs away and is halved; its systems once divided infinity by infinity in the refinement
    monkeypatch.setattr(richards, "ORDERED_FROM", 100)
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        result = richards.solve_richards(
            rectangle_mesh(1.0, 1.0, 4, 35), soil=SAND, gravity_direction=(0, -1), time=(0.0, 1000.0),
            initial_pressure_head=-1.0, prescribed_pressure_head={"top": 0.0}, mass="consistent", nonlinear_solver="picard")
    assert result.substeps[-1] > 1


def test_the_dissected_electrostatic_factor_gives_the_potential_of_the_default_one(monkeypatch):
    mesh = box_mesh(1.0, 1.0, 1.0, 8, 8, 8)
    eps = np.where(mesh.nodes[mesh.tets].mean(axis=1)[:, 2] < 0.5, 1.0, 11.7)
    original, orders = _elimination.Elimination.__call__, []

    def counted(self, factor, matrix):
        lu = original(self, factor, matrix)
        orders.append(lu is not None)
        return lu
    monkeypatch.setattr(_elimination.Elimination, "__call__", counted)

    def solved(couplings):
        monkeypatch.setattr(electrostatics3d, "DISSECTION_COUPLINGS", couplings)
        orders.clear()
        result = electrostatics3d.solve_electrostatics_3d(mesh, relative_permittivity=eps, conductors={"low": (mesh.boundary["z0"], 0.0),
                                                                                                      "high": (mesh.boundary["z1"], 1.0)})
        return np.asarray(result.electric_potential), list(orders)
    default, taken = solved(10**9)
    assert taken and not any(taken)
    dissected, taken = solved(0)
    assert taken and all(taken)
    assert np.max(np.abs(dissected - default)) <= 1e-12 * np.max(np.abs(default))


def test_the_symmetric_factor_of_a_mode_search_gives_the_modes_of_the_default_one(monkeypatch):
    mesh = rectangle_mesh(2.0, 1.5, 24, 18)
    x, y = mesh.nodes[mesh.triangles].mean(axis=1).T
    eps = np.where((np.abs(x - 1.0) < 0.35) & (np.abs(y - 0.75) < 0.2), 3.48**2, 1.444**2)
    original, fills = core_solve.pencil_factor, []

    def counted(matrix):
        lu = original(matrix)
        fills.append((lu.nnz, splu(matrix).nnz))
        return lu

    def modes(factor):
        monkeypatch.setattr(core_solve, "pencil_factor", factor)
        return np.sort_complex(_waveguide_kernels.solve_modes(mesh, eps, 2.0 * np.pi / 1.55, n_target=3.0, num_modes=4)[0].astype(complex))[::-1]
    fast, default = modes(counted), modes(splu)
    print(f"fill of the factors against the default order's {fills}, indices {fast.real}")
    assert fills and all(mine < 0.9 * theirs for mine, theirs in fills)
    assert np.max(np.abs(fast - default)) <= 1e-10


def test_topology_solves_with_a_kept_factor_as_with_a_new_one(monkeypatch):
    original, results = _topology._solved_with, []

    def compared(factor, matrix, rhs, start):
        x = original(factor, matrix, rhs, start)
        if x is not None:
            exact = splu(matrix).solve(rhs)
            gap = x - exact
            results.append(float(np.sqrt(abs(gap @ (matrix @ gap)) / (exact @ (matrix @ exact)))))
        return x
    monkeypatch.setattr(_topology, "KEPT_FROM", 100)
    monkeypatch.setattr(_topology, "_solved_with", compared)
    mesh = box_mesh(3.0, 1.0, 0.5, 12, 4, 2)
    held = {(int(n), k): 0.0 for n in mesh.boundary["x0"] for k in range(3)}
    optimize_compliance_3d(mesh, youngs_modulus=200e9, poisson_ratio=0.3, traction={"x1": (0.0, -1e6, 0.0)}, prescribed_displacement=held,
                           volume_fraction=0.3, filter_radius=0.3, penalization_exponent=3.0, minimum_stiffness_ratio=1e-9,
                           move_limit=0.2, relative_tolerance=1e-2, iteration_limit=30)
    print(f"{len(results)} solves with a kept factor, largest energy error {max(results, default=0):.1e}")
    assert len(results) >= 5
    assert max(results) <= 1e-11
