# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A SuperLU factorization whose memory cannot be allocated raises MemoryError, also where SuperLU itself reports it as
SystemError("gstrf was called with invalid arguments"); any other SystemError stays what it is."""
import numpy as np
import pytest
import scipy.sparse as sp

from galerkin import _elasticity3d, _thermal3d, box_mesh
from galerkin.core import solve
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.thermal3d import solve_steady_heat_3d
from galerkin.transient_heat3d import solve_transient_heat_3d

GSTRF = SystemError("gstrf was called with invalid arguments")
OTHER = SystemError("returned a result with an exception set")


def raising(failure):
    def factor(matrix, **options):
        raise failure
    return factor


def elastic(order):
    mesh = box_mesh(0.02, 0.01, 0.01, 2, 1, 1)
    mesh = mesh if order == 1 else QuadraticMesh3D.from_mesh(mesh)
    held = {(int(i), c): 0.0 for i in np.flatnonzero(mesh.nodes[:, 0] <= 1e-12) for c in range(3)}
    return solve_elasticity_3d(mesh, youngs_modulus=2e11, poisson_ratio=0.3, prescribed_displacement=held,
                               body_force_density=(0.0, 0.0, -7e4))


def heat():
    mesh = box_mesh(0.02, 0.01, 0.01, 2, 1, 1)
    held = {int(i): 300.0 for i in np.flatnonzero(mesh.nodes[:, 0] <= 1e-12)}
    return solve_steady_heat_3d(mesh, thermal_conductivity=10.0, prescribed_temperature=held, heat_source_density=1e5)


def warming():
    mesh = box_mesh(0.02, 0.01, 0.01, 2, 1, 1)
    held = {int(i): 300.0 for i in np.flatnonzero(mesh.nodes[:, 0] <= 1e-12)}
    return solve_transient_heat_3d(mesh, thermal_conductivity=10.0, volumetric_heat_capacity=1e6, initial_temperature=np.full(mesh.num_nodes, 300.0),
                                   prescribed_temperature=held, heat_source_density=1e5, time=[0.0, 1.0])


@pytest.mark.parametrize("module, name, run", [(_elasticity3d, "_scipy_splu", lambda: elastic(1)),
                                               (_elasticity3d, "_scipy_splu", lambda: elastic(2)),
                                               (solve, "splu", heat), (_thermal3d, "_scipy_splu", warming)],
                         ids=["elastic, order 1", "elastic, order 2", "steady heat", "transient heat"])
def test_a_failed_allocation_is_a_memory_error_and_another_failure_is_not(monkeypatch, module, name, run):
    monkeypatch.setattr(module, name, raising(GSTRF))
    with pytest.raises(MemoryError, match=r"not enough memory to factor the \d+ equations") as caught:
        run()
    assert caught.value.__cause__ is GSTRF
    monkeypatch.setattr(module, name, raising(OTHER))
    with pytest.raises(SystemError, match="exception set"):
        run()


def test_both_orderings_name_it_and_a_factor_keeps_its_bits():
    matrix = sp.diags([[-1.0] * 9, [4.0] * 10, [-1.0] * 9], [-1, 0, 1], format="csc")
    for options in (solve.spd_options(), dict(permc_spec=solve.DEFAULT_ORDERING)):
        with pytest.raises(MemoryError):
            solve.factored(raising(GSTRF), matrix, **options)
        with pytest.raises(MemoryError, match="^full$"):
            solve.factored(raising(MemoryError("full")), matrix, **options)
        b = np.arange(10.0)
        assert solve.factored(solve.splu, matrix, **options).solve(b).tobytes() == solve.splu(matrix, **options).solve(b).tobytes()
