# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``galerkin.thermoelasticity3d.ThermoelasticOperator3D``: one elastic operator, several temperature fields.

Each ``solve`` must equal ``solve_thermoelasticity_3d`` with the same arguments to the last bit: on the
direct path (at or below 10,000 free unknowns) every solve uses the one factorization; above it each solve is
iterated as a new solve would be (``RepeatedSolve.restart``), keeping the preconditioner and a factorization
once built. Also pinned: ``restart`` itself on a small chain (the next right-hand side is solved as by a new
instance, the kept factorization or its failure is not built again).
"""
import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import galerkin._spd_solve as spd
from galerkin import box_mesh
from galerkin.thermoelasticity3d import ThermoelasticOperator3D, solve_thermoelasticity_3d

E, NU, ALPHA, T0 = 2e11, 0.3, 1.2e-5, 300.0


def fields(result):
    return [np.asarray(getattr(result, k)) for k in ("displacement", "strain", "stress", "applied_force",
                                                      "reaction_force", "residual_force")]


def same_bits(a, b):
    for x, y in zip(fields(a), fields(b)):
        assert x.dtype == y.dtype and x.shape == y.shape and x.tobytes() == y.tobytes()


def held_face(mesh, tag="x0"):
    return {(int(n), c): 0.0 for n in mesh.boundary[tag] for c in range(3)}


def temperatures(mesh, count=3):
    x = mesh.nodes
    return [T0 + 40.0 * (k + 1) * (x[:, 0] / x[:, 0].max()) + 5.0 * k * np.sin(7.0 * x[:, 1] / x[:, 1].max())
            for k in range(count)]


def operator_and_reference(mesh, **mechanical):
    options = dict(youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=held_face(mesh), **mechanical)
    return ThermoelasticOperator3D(mesh, **options), lambda **thermal: solve_thermoelasticity_3d(mesh, **options,
                                                                                                   **thermal)


def test_on_the_direct_path_every_solve_is_the_one_call_solve():
    mesh = box_mesh(0.04, 0.01, 0.01, 8, 2, 2)                      # a cantilever: factored at construction
    op, reference = operator_and_reference(mesh, traction={"x1": np.array([0.0, 0.0, -1e5])})
    assert not isinstance(op._system.factor, spd.RepeatedSolve)
    for T in temperatures(mesh):
        thermal = dict(temperature=T, stress_free_temperature=T0, linear_expansion_coefficient=ALPHA)
        same_bits(op.solve(**thermal), reference(**thermal))
    strain = np.linspace(1e-5, 3e-4, mesh.num_tets)
    thermal = dict(temperature=temperatures(mesh)[0], stress_free_temperature=T0, linear_expansion_coefficient=0.0,
                   thermal_strain=strain)
    same_bits(op.solve(**thermal), reference(**thermal))


def test_above_ten_thousand_unknowns_each_solve_is_iterated_as_a_new_one():
    mesh = box_mesh(0.02, 0.02, 0.02, 15, 15, 15)                   # 12,288 unknowns, held on a face: iterated
    op, reference = operator_and_reference(mesh)
    solver = op._system.factor
    assert isinstance(solver, spd.RepeatedSolve) and solver.unknowns > spd.ITERATIVE_ABOVE
    for T in temperatures(mesh):
        thermal = dict(temperature=T, stress_free_temperature=T0, linear_expansion_coefficient=ALPHA)
        same_bits(op.solve(**thermal), reference(**thermal))
        assert solver.iterated >= 1 and solver.factorizations == 0


def test_the_arguments_are_checked_as_the_one_call_solve_checks_them():
    mesh = box_mesh(0.04, 0.01, 0.01, 4, 1, 1)
    op, _ = operator_and_reference(mesh)
    with pytest.raises(ValueError, match="nonnegative"):
        op.solve(temperature=np.full(mesh.num_nodes, -1.0), stress_free_temperature=T0,
                 linear_expansion_coefficient=ALPHA)
    with pytest.raises(ValueError, match="thermal_strain"):
        op.solve(temperature=np.full(mesh.num_nodes, T0), stress_free_temperature=T0, linear_expansion_coefficient=0,
                 thermal_strain=np.ones(3))
    with pytest.raises(TypeError):
        ThermoelasticOperator3D(object(), youngs_modulus=E, poisson_ratio=NU, prescribed_displacement={})


def chain(n=60):
    return sp.diags_array([-np.ones(n - 1), 2.0 * np.ones(n), -np.ones(n - 1)], offsets=[-1, 0, 1], format="csc")


class Direct:
    def __init__(self, matrix, fail=False):
        self.matrix, self.built, self.fail = matrix, 0, fail

    def __call__(self):
        self.built += 1
        if self.fail:
            raise ValueError("factorization failed")
        return spla.splu(self.matrix)


def repeated(direct):
    solver = spd.RepeatedSolve(direct.matrix, direct, correction_limit=1e-10)
    solver.budget = 10 ** 9
    return solver


def test_restart_solves_as_a_new_instance_and_keeps_the_factorization():
    matrix = chain()
    direct = Direct(matrix)
    solver = repeated(direct)
    b = [np.sin(np.arange(60) * (k + 1.0)) for k in range(3)]
    solver.solve(b[0])
    solver.use_direct()
    assert solver.factorizations == 1 and direct.built == 1
    solver.restart()
    assert solver.factorizations == solver.iterations == solver.iterated == 0
    fresh = repeated(Direct(matrix))
    assert solver.solve(b[1]).tobytes() == fresh.solve(b[1]).tobytes() and solver.iterated == 1
    assert solver.use_direct() is solver.use_direct() and solver.factorizations == 1 and direct.built == 1
    assert solver.solve(b[2]).tobytes() == fresh.use_direct().solve(b[2]).tobytes()


def test_restart_keeps_a_failed_factorization_without_building_it_again():
    direct = Direct(chain(), fail=True)
    solver = repeated(direct)
    with pytest.raises(ValueError) as first:
        solver.use_direct()
    solver.restart()
    assert solver.solve(np.ones(60)) is not None and solver.iterated == 1     # iterated again, as a new instance
    with pytest.raises(ValueError) as again:
        solver.use_direct()
    assert again.value is first.value and direct.built == 1
