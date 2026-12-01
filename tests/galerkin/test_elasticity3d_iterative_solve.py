# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D elastic equilibrium above 10,000 free unknowns: the iteration accepted by a correction, else today's factorization.

At or below 10,000 free unknowns ``ElasticEquilibrium`` (and ``QuadraticEquilibrium``) factor the
supported operator at construction, as in earlier releases. Above it, when the operator is the
symmetric free block (no spring interface), nothing is factored at construction: each right-hand side
goes to ``galerkin._spd_solve.RepeatedSolve``, whose iteration is accepted when a correction on the
recomputed residual changed no unknown by more than 1e-10 of the largest. The factorization of
earlier releases is built once per operator, at the first right-hand side that is not accepted, when
the summed iterations pass ``iteration_cap(n) * n // 10,000``, or when a later check of the solve
fails on an iterated result; from then on it solves every right-hand side, and its result or refusal
is final.

The reference of the gates is the exact solution of the assembled system (the factorization refined
with the residual accumulated in extended precision), carried through the same field recovery:

- E1 max|u - u_exact| <= 1e-10 max|u_exact|;
- E2 the max-norm residual of every iterated vector <= 1e-12;
- E3 each support reaction, per node and summed per axis, within 1e-10 of the sum of the absolute
  nodal forces;
- E4 no factorization and at most two corrections;
- E5 max|stress - stress_exact| <= 1e-9 max|stress_exact|;
- E6 where the factorization decides, the fields are those of earlier releases, byte for byte, with
  exactly one factorization.

With ``OPENPHYSICS_ELASTIC3D_SOLVER_GATES=1`` the same gates run on five larger systems (26,460 to
79,380 unknowns, each with one reference factorization; main tier).

Tests: T1 the boundary; T2 the gates on a cube, on two bonded bodies (two solves a call) and on
ten-node tetrahedra; T3 a thin plate reaches the cap, and one factorization serves every later load;
T4 the summed iterations; T5 a check failing on an iterated result, and a refusal that does not come
from one; T6 a spring interface keeps the factorization at construction; T7 bodies with a rigid
motion left free are refused before any operator exists; T8 a factorization that raises at the first
solve is the same refusal as at construction; T9 a modulus whose diagonal is below 2^-960 is not
iterated.
"""
import os

import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import galerkin._elasticity3d as e3
import galerkin._spd_solve as spd
from galerkin._quadratic_elasticity3d import QuadraticEquilibrium
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

N = 10_000
FULL = os.environ.get("OPENPHYSICS_ELASTIC3D_SOLVER_GATES") == "1"      # the five larger cases (main tier)
STEEL = {"youngs_modulus": 200e9, "poisson_ratio": 0.3}
FIELDS = ("displacement", "strain", "stress", "reaction_force", "residual_force")


def held(nodes, axis=2):
    face = np.flatnonzero(np.asarray(nodes)[:, axis] <= 1e-12)
    return {(int(i), c): 0.0 for i in face for c in range(3)}, face


def strain_of(mesh, scale=1.2e-3):
    z = mesh.nodes[mesh.tets].mean(axis=1)[:, 2]
    return scale * (0.5 + z / mesh.nodes[:, 2].max())


def earlier(build):
    """The same call through the solve of earlier releases: the threshold raised, so the operator is factored."""
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(spd, "ITERATIVE_ABOVE", 10 ** 12)
        return build()


class Exact:
    """A stand-in solver returning the exact solution of the operator for each right-hand side."""

    def __init__(self, matrix):
        self.matrix = sp.csr_array(matrix)
        self.factor = spla.splu(self.matrix.tocsc())
        self.rows = np.repeat(np.arange(self.matrix.shape[0]), np.diff(self.matrix.indptr))
        self.data = self.matrix.data.astype(np.longdouble)

    def solve(self, b):
        x = self.factor.solve(b)
        for _ in range(6):
            product = np.zeros(len(b), dtype=np.longdouble)
            np.add.at(product, self.rows, self.data * x.astype(np.longdouble)[self.matrix.indices])
            x = x + self.factor.solve((b.astype(np.longdouble) - product).astype(float))
        return x


def observed(system, *load):
    """``(fields, exact fields, record)``: the solve as it is, and the same recovery from the exact solutions."""
    solver = system.factor
    assert isinstance(solver, spd.RepeatedSolve)
    record = {"pairs": [], "corrections": []}
    solve = solver.solve

    def recorded(b):
        x = solve(b)
        record["pairs"].append((np.array(b), x))
        record["corrections"].append(solver.last.get("corrections"))
        return x
    solver.solve = recorded
    fields = system.fields(*load)
    solver.solve = solve
    system.factor = Exact(solver.matrix)
    try:
        exact = system.fields(*load)
    finally:
        system.factor = solver
    return fields, exact, record


def gates(name, system, fields, exact, record, support):
    solver = system.factor
    u, u_exact = fields["displacement"], exact["displacement"]
    e1 = float(np.max(np.abs(u - u_exact)) / np.max(np.abs(u_exact)))
    e2 = max(spd.residual_measure(solver.matrix, x, b, np.arange(len(b))) for b, x in record["pairs"])
    forces = float(np.abs(exact["applied_force"]).sum() + np.abs(exact["reaction_force"]).sum())
    difference = fields["reaction_force"][support] - exact["reaction_force"][support]
    e3_node, e3_total = float(np.max(np.abs(difference))) / forces, float(np.max(np.abs(difference.sum(axis=0)))) / forces
    e5 = float(np.max(np.abs(fields["stress"] - exact["stress"])) / np.max(np.abs(exact["stress"])))
    print("ELASTIC-GATES", {"case": name, "unknowns": solver.unknowns, "E1": e1, "E2": e2, "E3_node": e3_node,
                            "E3_total": e3_total, "E5": e5, "iterations": solver.iterations,
                            "corrections": record["corrections"], "last_correction": solver.last.get("last_correction"),
                            "solves": len(record["pairs"]), "factorizations": solver.factorizations})
    assert e1 <= 1e-10                                                                    # E1
    assert e2 <= 1e-12                                                                    # E2
    assert e3_node <= 1e-10 and e3_total <= 1e-10                                         # E3
    assert solver.factorizations == 0 and solver.iterated == len(record["pairs"])         # E4
    assert all(1 <= c <= 2 for c in record["corrections"])
    assert e5 <= 1e-9                                                                     # E5


def same_bytes(new, old):
    for key in FIELDS:
        assert new[key].tobytes() == old[key].tobytes(), key


def cube(n, **options):
    mesh = box_mesh(0.01, 0.01, 0.01, n, n, n)
    support, face = held(mesh.nodes)
    return mesh, face, lambda: e3.ElasticEquilibrium(mesh, prescribed_displacement=support, **{**STEEL, **options})


def boundary_system(free):
    """A 14 x 14 x 16 box held on z0, with further components held from the top down so that ``free`` stay free."""
    mesh = box_mesh(0.01, 0.01, 0.01, 14, 14, 16)
    support, face = held(mesh.nodes)
    down = np.argsort(-mesh.nodes[:, 2], kind="stable")
    extra = [(int(i), c) for i in down for c in range(3)][:3 * mesh.num_nodes - len(support) - free]
    support.update(dict.fromkeys(extra, 0.0))
    return mesh, face, lambda: e3.ElasticEquilibrium(mesh, prescribed_displacement=support, **STEEL)


def test_t1_ten_thousand_unknowns_are_factored_at_construction_and_one_more_is_iterated(monkeypatch):
    built = []
    factor = e3._factor
    monkeypatch.setattr(e3, "_factor", lambda operator: built.append(operator.shape[0]) or factor(operator))
    mesh, face, build = boundary_system(N)
    at = build()
    assert at.free.size == N == spd.ITERATIVE_ABOVE and built == [N] and not isinstance(at.factor, spd.RepeatedSolve)
    same_bytes(at.fields(strain_of(mesh)), earlier(lambda: build().fields(strain_of(mesh))))
    built.clear()
    mesh, face, build = boundary_system(N + 1)
    above = build()
    assert above.free.size == N + 1 and built == [] and isinstance(above.factor, spd.RepeatedSolve)
    assert e3._CORRECTION_LIMIT == above.factor.correction_limit == 1e-10
    fields, exact, record = observed(above, strain_of(mesh))
    assert built == []
    gates("T1 box, 10,001", above, fields, exact, record, face)


def test_t2_a_cube_meets_the_gates():
    mesh, face, build = cube(16)
    system = build()
    assert system.free.size == 13_872
    block = system.factor.matrix
    assert abs(block - block.T).max() <= 1e-12 * abs(block).max()
    fields, exact, record = observed(system, strain_of(mesh))
    gates("T2 cube 16^3", system, fields, exact, record, face)


def two_bodies(n):
    lower, upper = (box_mesh(0.01, 0.01, 0.005, n, n, n // 2) for _ in range(2))
    shift = lower.num_nodes
    faces = {"lower_" + tag: tris for tag, tris in lower.tagged_faces.items()}
    faces.update({"upper_" + tag: tris + shift for tag, tris in upper.tagged_faces.items()})
    mesh = Mesh3D(np.vstack([lower.nodes, upper.nodes + [0, 0, 0.005]]), np.vstack([lower.tets, upper.tets + shift]),
                  regions=np.repeat([0, 1], [lower.num_tets, upper.num_tets]), region_names=["lower", "upper"],
                  tagged_faces=faces)
    base = np.unique(mesh.tagged_faces["lower_z0"])
    options = {"youngs_modulus": {"lower": 170e9, "upper": 70e9}, "poisson_ratio": {"lower": 0.28, "upper": 0.17},
               "prescribed_displacement": {(int(i), c): 0.0 for i in base for c in range(3)}}
    return mesh, base, options, np.where(mesh.regions == 0, 2.6e-6, 17e-6) * 100.0


BOND = [("lower_z1", "upper_z0")]


def test_t2_two_bonded_bodies_meet_the_gates_with_two_solves_a_call():
    mesh, base, options, strain = two_bodies(16)
    system = e3.ElasticEquilibrium(mesh, bonded_interfaces=BOND, **options)
    assert system.free.size == 13_872
    block = system.factor.matrix
    assert abs(block - block.T).max() <= 1e-12 * abs(block).max()
    fields, exact, record = observed(system, strain)
    assert len(record["pairs"]) == 2                                   # the load, and the refinement against the stresses
    gates("T2 bonded bodies", system, fields, exact, record, base)


def test_t2_ten_node_tetrahedra_meet_the_gates():
    mesh = QuadraticMesh3D.from_mesh(box_mesh(0.01, 0.01, 0.01, 8, 8, 8))
    support, face = held(mesh.nodes)
    system = QuadraticEquilibrium(mesh, prescribed_displacement=support, body_force_density=(0.0, 3e4, -7.8e4), **STEEL)
    assert system.free.size == 13_872
    fields, exact, record = observed(system)
    assert len(record["pairs"]) == 2
    gates("T2 ten-node cube", system, fields, exact, record, face)


def plate():
    mesh = box_mesh(0.01, 0.01, 1e-4, 60, 60, 2)
    support, _ = held(mesh.nodes, axis=0)
    return mesh, lambda: e3.ElasticEquilibrium(mesh, prescribed_displacement=support, body_force_density=(0.0, 0.0, -7.8e4), **STEEL)


def test_t3_a_thin_plate_reaches_the_cap_and_one_factorization_serves_every_later_load():
    mesh, build = plate()
    system = build()
    solver = system.factor
    assert system.free.size == 32_940 and isinstance(solver, spd.RepeatedSolve)
    first = system.fields()
    cap = spd.iteration_cap(32_940)
    assert cap == 3_206 and (solver.iterations, solver.iterated, solver.factorizations) == (cap, 0, 1)
    second = system.fields(strain_of(mesh))
    assert (solver.iterations, solver.iterated, solver.factorizations) == (cap, 0, 1)
    old = earlier(build)
    same_bytes(first, old.fields())                                                       # E6
    same_bytes(second, old.fields(strain_of(mesh)))


def test_t4_the_summed_iterations_switch_to_the_factorization():
    mesh, face, build = cube(16)
    system = build()
    solver = system.factor
    assert solver.budget == spd.iteration_cap(13_872) * 13_872 // N == 3_333
    loads = [strain_of(mesh, 1e-3 * (1 + i)) for i in range(12)]
    results = [system.fields(load) for load in loads]
    print("ELASTIC-GATES T4", {"iterated": solver.iterated, "iterations": solver.iterations, "budget": solver.budget})
    assert 2 <= solver.iterated <= 7 and solver.factorizations == 1
    assert solver.iterations > solver.budget                                              # what made it switch
    old = earlier(build)
    for load, result in zip(loads[solver.iterated:], results[solver.iterated:]):
        same_bytes(result, old.fields(load))                                              # E6 from the switch on


def test_t5_a_check_failing_on_an_iterated_result_goes_to_the_factorization(monkeypatch):
    mesh, face, build = cube(16)
    system = build()
    solver = system.factor
    calls = []
    inner = system._fields
    system._fields = lambda *args, **options: calls.append(1) or inner(*args, **options)
    with pytest.raises(ValueError, match="nonfinite"):
        system.fields(np.full(mesh.num_tets, np.nan))                  # a refusal that no iterated result is part of
    assert solver.iterated == 0 and calls == [1]                       # raised as it is, not solved again
    system = build()
    solver = system.factor
    solve = solver.solve

    def not_finite(b):                                                 # a stand-in: an "accepted" vector that is not finite
        if solver.factorizations:
            return solve(b)
        solver.iterated += 1
        return np.full(len(b), np.nan)
    solver.solve = not_finite
    result = system.fields(strain_of(mesh))
    assert solver.factorizations == 1
    same_bytes(result, earlier(build).fields(strain_of(mesh)))


def test_t6_a_spring_interface_keeps_the_factorization_at_construction():
    mesh, base, options, strain = two_bodies(16)
    springs = e3.ElasticEquilibrium(mesh, interface_normal_stiffness={BOND[0]: 1e15},
                                    interface_tangential_stiffness={BOND[0]: 1e15}, **options)
    assert springs.spring is not None and springs.free.size > N
    assert not isinstance(springs.factor, spd.RepeatedSolve)
    springs.fields(strain)


@pytest.mark.parametrize("support", ["none", "rollers", "one body not held"])
@pytest.mark.parametrize("balanced", [True, False])
def test_t7_a_rigid_motion_left_free_is_refused_before_any_operator(monkeypatch, support, balanced):
    if support == "one body not held":
        mesh, base, options, _ = two_bodies(16)                        # no bond: the upper body is free
    else:
        mesh = box_mesh(0.01, 0.01, 0.01, 16, 16, 16)
        full, _ = held(mesh.nodes)
        options = dict(STEEL, prescribed_displacement={} if support == "none" else
                       {key: value for key, value in full.items() if key[1] == 2})
    assert 3 * mesh.num_nodes - len(options["prescribed_displacement"]) > N
    monkeypatch.setattr(spd, "_iterate", lambda *a, **k: pytest.fail("the iteration was called"))
    monkeypatch.setattr(e3, "splu", lambda *a, **k: pytest.fail("a factorization was asked for"))
    monkeypatch.setattr(spd, "RepeatedSolve", lambda *a, **k: pytest.fail("the operator was reached"))
    with pytest.raises(ValueError, match="has unconstrained rigid-body modes"):
        system = e3.ElasticEquilibrium(mesh, body_force_density=None if balanced else (0.0, 3e4, -7.8e4), **options)
        system.fields(np.full(mesh.num_tets, 1.2e-3) if balanced else None)


def test_t8_a_factorization_that_raises_at_the_first_solve_is_the_refusal_of_construction(monkeypatch):
    mesh, face, build = cube(16)

    def singular(operator):
        raise RuntimeError("Factor is exactly singular")
    monkeypatch.setattr(e3, "splu", singular)
    with pytest.raises(ValueError, match="^singular supported elastic system$"):
        earlier(build)                                                 # earlier releases: at construction
    system = build()                                                   # now: nothing is factored yet
    monkeypatch.setattr(spd, "iteration_cap", lambda n: 3)
    with pytest.raises(ValueError, match="^singular supported elastic system$"):
        system.fields(strain_of(mesh))


def test_t9_a_modulus_whose_diagonal_is_below_the_floor_is_not_iterated():
    mesh, face, build = cube(16, youngs_modulus=1e-290)
    system = build()
    solver = system.factor
    assert isinstance(solver, spd.RepeatedSolve) and solver.matrix.diagonal().min() < spd.DIAGONAL_FLOOR
    result = system.fields(strain_of(mesh))
    assert (solver.iterated, solver.iterations, solver.factorizations) == (0, 0, 1)
    same_bytes(result, earlier(build).fields(strain_of(mesh)))


def _large_cube(n):
    mesh, face, build = cube(n)
    return build(), face, (strain_of(mesh),)


def _large_column():
    mesh = box_mesh(0.01, 0.01, 0.03, 20, 20, 60)
    support, face = held(mesh.nodes)
    return e3.ElasticEquilibrium(mesh, prescribed_displacement=support, **STEEL), face, (strain_of(mesh),)


def _large_ten_node():
    mesh = QuadraticMesh3D.from_mesh(box_mesh(0.01, 0.01, 0.01, 10, 10, 10))
    support, face = held(mesh.nodes)
    return QuadraticEquilibrium(mesh, prescribed_displacement=support, body_force_density=(0.0, 3e4, -7.8e4), **STEEL), face, ()


def _large_bonded():
    mesh, base, options, strain = two_bodies(24)
    return e3.ElasticEquilibrium(mesh, bonded_interfaces=BOND, **options), base, (strain,)


LARGE = {"cube-26460": (lambda: _large_cube(20), 26_460), "cube-70644": (lambda: _large_cube(28), 70_644),
         "column-79380": (_large_column, 79_380), "ten-node-cube-26460": (_large_ten_node, 26_460),
         "bonded-45000": (_large_bonded, 45_000)}


def test_the_registered_large_cases_are_the_ones_listed():
    """Runs in every tier: the cases the main-tier job must report."""
    assert list(LARGE) == ["cube-26460", "cube-70644", "column-79380", "ten-node-cube-26460", "bonded-45000"]


if FULL:
    @pytest.mark.parametrize("name", LARGE)
    def test_the_large_cases_meet_the_gates(name):
        build, unknowns = LARGE[name]
        system, support, load = build()
        assert system.free.size == unknowns
        fields, exact, record = observed(system, *load)
        gates(name, system, fields, exact, record, support)
