# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``Elasticity3DResult.solver_path``: what a 3D elastic solve did (preconditioner, iterations, factorization),
on the three paths of galerkin's rule: a small system factored, a compact body above the iteration threshold
iterated, and a slender body whose supports reach far factored at once. It only reports: the fields are those
the solve gave before it existed (they are compared with a second, independent solve of the same problem)."""
import numpy as np
import pytest

from galerkin import box_mesh
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.thermoelasticity3d import ThermoelasticOperator3D, solve_thermoelasticity_3d


def held(mesh, tag):
    return {(int(n), c): 0.0 for n in mesh.boundary[tag] for c in range(3)}


def solve(mesh, **extra):
    return solve_elasticity_3d(mesh, youngs_modulus=2e11, poisson_ratio=0.3, prescribed_displacement=held(mesh, "x0"),
                               traction={"x1": (0.0, -1e6, 0.0)}, **extra)


def test_a_small_system_is_factored():
    path = solve(box_mesh(0.02, 0.01, 0.01, 4, 2, 2)).solver_path
    assert dict(path) == dict(preconditioner=None, iterations=0, factorized=True)


def test_a_compact_body_is_iterated_and_a_slender_one_factored():
    compact = solve(box_mesh(0.02, 0.02, 0.02, 16, 16, 16))
    path = compact.solver_path
    assert path["preconditioner"] == "diagonal" and path["iterations"] > 0 and path["factorized"] is False
    slender = solve(box_mesh(0.2, 0.01, 0.01, 60, 3, 3))
    assert dict(slender.solver_path) == dict(preconditioner=None, iterations=0, factorized=True)
    # without the fallback the same iteration is reported
    alone = solve(box_mesh(0.02, 0.02, 0.02, 16, 16, 16), direct_fallback=False)
    assert dict(alone.solver_path) == dict(path)
    with pytest.raises(TypeError):
        path["iterations"] = 0                                   # read-only


def test_the_fields_do_not_change():
    mesh = box_mesh(0.02, 0.02, 0.02, 16, 16, 16)
    a, b = solve(mesh), solve(mesh)
    for name in ("displacement", "strain", "stress", "applied_force", "reaction_force", "residual_force"):
        assert np.array_equal(getattr(a, name), getattr(b, name)), name
    assert a.solver_path == b.solver_path


def test_the_thermoelastic_solve_and_operator_report_their_path():
    mesh = box_mesh(0.02, 0.01, 0.01, 4, 2, 2)
    common = dict(youngs_modulus=2e11, poisson_ratio=0.3, prescribed_displacement=held(mesh, "x0"))
    temperature = np.full(mesh.num_nodes, 350.0)
    one = solve_thermoelasticity_3d(mesh, temperature=temperature, stress_free_temperature=300.0,
                                    linear_expansion_coefficient=1.2e-5, **common)
    assert one.solver_path["factorized"] is True
    operator = ThermoelasticOperator3D(mesh, **common)
    two = operator.solve(temperature=temperature, stress_free_temperature=300.0, linear_expansion_coefficient=1.2e-5)
    assert dict(two.solver_path) == dict(one.solver_path)
    assert np.array_equal(two.displacement, one.displacement)
