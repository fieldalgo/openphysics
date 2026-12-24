# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D elastic equilibrium with ``direct_fallback=False``: the iteration alone above 10,000 free unknowns.

``direct_fallback=True`` (the default) is the solve of ``test_elasticity3d_iterative_solve.py``. With
``False`` a system of more than 10,000 free unknowns is given to the iteration whatever its reach from the
supports, and nothing is ever factored: a right-hand side the iteration does not accept, and an operator
the iteration cannot be given (a spring interface), are refused with ValueError. At or below 10,000 free
unknowns the argument changes nothing.

D1 at 10,000 unknowns the fields are those of the default, byte for byte, and the operator is factored;
D2 a cantilever that reaches 3.6 thicknesses (factored by default) is iterated, nothing is factored, and
   the gates of the iterative solve hold against the exact solution of the assembled system;
D3 a nearly incompressible cube reaches the cap: the call is refused, nothing is factored, and a second
   call is the same refusal without another iteration;
D4 a check that fails on an iterated result is the refusal too;
D5 a spring interface is refused at construction, before any solve;
D6 the public functions pass the argument through; D7 a value that is not a bool is a TypeError;
D8 with preconditioner="amg" the iteration is AMG-preconditioned, an accepted right-hand side builds no
   factorization and a check that fails is the same refusal (AMG beyond the reach rule is not validated).
"""
import numpy as np
import pytest

import galerkin._elasticity3d as e3
import galerkin._spd_solve as spd
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
from test_elasticity3d_iterative_solve import (BOND, N, STEEL, boundary_system, cantilever, cube, gates, held,
                                               observed, reach_of, same_bytes, strain_of, two_bodies)

REFUSAL = "direct_fallback is off, so nothing was factored$"


@pytest.fixture
def factored(monkeypatch):
    """The unknown counts of every factorization built during the test."""
    built, factor = [], e3._definite_factor
    monkeypatch.setattr(e3, "_definite_factor", lambda operator, dissected: built.append(operator.shape[0]) or factor(operator, dissected))
    return built


def without_fallback(mesh, support, **options):
    return e3.ElasticEquilibrium(mesh, prescribed_displacement=support, direct_fallback=False, **{**STEEL, **options})


def test_d1_at_the_threshold_the_argument_changes_nothing(factored):
    mesh, face, build = boundary_system(N)
    default = build()
    support = {(int(dof) // 3, int(dof) % 3): 0.0 for dof in default.supports}       # the same supports again
    off = e3.ElasticEquilibrium(mesh, prescribed_displacement=support, direct_fallback=False, **STEEL)
    assert off.free.size == N == spd.ITERATIVE_ABOVE and factored == [N, N]
    assert not isinstance(off.factor, spd.RepeatedSolve)
    same_bytes(off.fields(strain_of(mesh)), default.fields(strain_of(mesh)))


def test_d2_a_far_reaching_body_is_iterated_and_meets_the_gates(factored):
    mesh, support, build = cantilever(0.036, 36)
    assert abs(reach_of(mesh, support) - 3.6) < 1e-12 and reach_of(mesh, support) > e3.REACH_LIMIT
    default = build()
    assert factored == [13_068] and not isinstance(default.factor, spd.RepeatedSolve)
    system = without_fallback(mesh, support, body_force_density=(0.0, 0.0, -7.8e4))
    assert system.free.size == 13_068 and isinstance(system.factor, spd.RepeatedSolve)
    fields, exact, record = observed(system)
    base = np.unique([node for node, _component in support])
    gates("D2 cantilever, reach 3.6, no fallback", system, fields, exact, record, base)
    assert factored == [13_068] and system.factor.factorizations == 0      # only the default's own


def test_d3_a_system_that_reaches_the_cap_is_refused_and_nothing_is_factored(factored):
    mesh, face, _build = cube(16)
    support, _ = held(mesh.nodes)
    system = without_fallback(mesh, support, poisson_ratio=0.499)
    solver = system.factor
    assert system.free.size == 13_872 and isinstance(solver, spd.RepeatedSolve)
    with pytest.raises(ValueError, match="^the elastic system of 13,872 unknowns was not solved: the iteration was "
                                         "not accepted .*" + REFUSAL):
        system.fields(strain_of(mesh))
    cap = spd.iteration_cap(13_872)
    assert (solver.iterations, solver.iterated, solver.factorizations) == (cap, 0, 0)
    with pytest.raises(ValueError, match=REFUSAL):
        system.fields(strain_of(mesh, 3e-3))
    assert (solver.iterations, solver.iterated, solver.factorizations) == (cap, 0, 0) and factored == []


def test_d4_a_check_that_fails_on_an_iterated_result_is_the_refusal(monkeypatch, factored):
    mesh, face, _build = cube(16)
    support, _ = held(mesh.nodes)
    system = without_fallback(mesh, support)
    inner = system._fields

    def failing(*args, **kwargs):
        inner(*args, **kwargs)
        raise ValueError("a check of the solve")
    monkeypatch.setattr(system, "_fields", failing)
    with pytest.raises(ValueError, match=REFUSAL):
        system.fields(strain_of(mesh))
    assert system.factor.iterated == 1 and factored == []


def test_d5_a_spring_interface_is_refused_at_construction(factored):
    mesh, base, options, _strain = two_bodies(16)
    with pytest.raises(ValueError, match="^the elastic system of [0-9,]+ unknowns was not solved: this system cannot "
                                         "be given to the iteration .*" + REFUSAL):
        e3.ElasticEquilibrium(mesh, interface_normal_stiffness={BOND[0]: 1e15},
                              interface_tangential_stiffness={BOND[0]: 1e15}, direct_fallback=False, **options)
    assert factored == []


def test_d6_the_public_functions_pass_the_argument_through(factored):
    mesh, face, _build = cube(16)
    support, _ = held(mesh.nodes)
    stiff = {**STEEL, "poisson_ratio": 0.499}
    with pytest.raises(ValueError, match=REFUSAL):
        solve_elasticity_3d(mesh, prescribed_displacement=support, body_force_density=(0.0, 0.0, -7.8e4),
                            direct_fallback=False, **stiff)
    with pytest.raises(ValueError, match=REFUSAL):
        solve_thermoelasticity_3d(mesh, temperature=np.full(mesh.num_nodes, 350.0), stress_free_temperature=300.0,
                                  linear_expansion_coefficient=12e-6, prescribed_displacement=support,
                                  direct_fallback=False, **stiff)
    assert factored == []
    iterated = solve_thermoelasticity_3d(mesh, temperature=np.full(mesh.num_nodes, 350.0),
                                         stress_free_temperature=300.0, linear_expansion_coefficient=12e-6,
                                         prescribed_displacement=support, direct_fallback=False, **STEEL)
    assert factored == []
    default = solve_thermoelasticity_3d(mesh, temperature=np.full(mesh.num_nodes, 350.0),
                                        stress_free_temperature=300.0, linear_expansion_coefficient=12e-6,
                                        prescribed_displacement=support, **STEEL)
    assert factored == []                                # a cube held on its face is iterated by default too
    assert iterated.displacement.tobytes() == default.displacement.tobytes()


@pytest.mark.parametrize("value", [0, 1, None, "no", 0.0])
def test_d7_a_value_that_is_not_a_bool_is_a_type_error(value):
    mesh, face, _build = cube(4)
    support, _ = held(mesh.nodes)
    with pytest.raises(TypeError, match="^direct_fallback must be True or False$"):
        e3.ElasticEquilibrium(mesh, prescribed_displacement=support, direct_fallback=value, **STEEL)


def test_d8_amg_without_fallback_iterates_with_amg_and_never_factors(monkeypatch, factored):
    hierarchies, builder = [], e3._amg_builder
    monkeypatch.setattr(e3, "_amg_builder", lambda *args: hierarchies.append(args[1].shape[0]) or builder(*args))
    mesh, face, _build = cube(16)
    support, _ = held(mesh.nodes)
    system = without_fallback(mesh, support, preconditioner="amg", body_force_density=(0.0, 0.0, -7.8e4))
    assert system.free.size == 13_872 and isinstance(system.factor, spd.RepeatedSolve) and hierarchies
    system.fields(strain_of(mesh))
    assert system.factor.iterated == 1 and system.factor.factorizations == 0 and factored == []
    inner = system._fields

    def failing(*args, **kwargs):
        inner(*args, **kwargs)
        raise ValueError("a check of the solve")
    monkeypatch.setattr(system, "_fields", failing)
    with pytest.raises(ValueError, match=REFUSAL):
        system.fields(strain_of(mesh, 3e-3))
    assert system.factor.factorizations == 0 and factored == []
