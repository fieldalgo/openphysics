# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D elastic equilibrium above 10,000 free unknowns: the iteration accepted by a correction, else today's factorization.

At or below 10,000 free unknowns ``ElasticEquilibrium`` (and ``QuadraticEquilibrium``) factor the
supported operator at construction, as in earlier releases. Above it, when the operator is the
symmetric free block (no spring interface) and the body does not reach further from its supports than
3.5 times its thickness (``support_reach``: for each displacement component the largest distance
from a node to the nearest node where that component is prescribed, the largest of the three, over
the smallest extent of the bounding box), nothing is factored at construction: each right-hand side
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

With ``OPENPHYSICS_ELASTIC3D_SOLVER_GATES=1`` (main tier) the same gates run on five larger systems
(26,460 to 79,380 unknowns, each with one reference factorization), and the hinge cases of T11 run
under their two further loads.

Tests: T1 the boundary; T2 the gates on a cube, on two bonded bodies (two solves a call) and on
ten-node tetrahedra; T3 a nearly incompressible cube stops at the first solve's limit, and one factorization serves
every later load;
T4 the summed iterations; T5 a check failing on an iterated result, and a refusal that does not come
from one; T6 a spring interface keeps the factorization at construction; T7 bodies with a rigid
motion left free are refused before any operator exists; T8 a factorization that raises at the first
solve is the same refusal as at construction; T9 a modulus whose diagonal is below 2^-960 is not
iterated; T10 the reach: cantilevers at 3.4 and 3.6, at exactly 3.5, a thin plate held on an edge and on
its large face, a support of one component alone (a far-end roller, plane strain) that does not shorten
the reach of the others, and the measure on exact inputs; T11 the iteration is entered only when every
supported component is one rigid body: a part hanging on one node or along one edge is refused at
construction (unconstrained rigid-body modes, 3 and 1 free motions), a ring of edge hinges, which holds
its parts, is factored at construction with the outcome of earlier releases (the same bytes), a part
meeting the rest in three separate nodes is entered, and the count of rigid parts and the collinearity
test on exact inputs.
"""
import os
import re

import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import galerkin._elasticity3d as e3
import galerkin._spd_solve as spd
from galerkin import _elimination
from galerkin.core.cholesky import NotPositive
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
    factor = e3._definite_factor
    monkeypatch.setattr(e3, "_definite_factor", lambda operator, dissected: built.append(operator.shape[0]) or factor(operator, dissected))
    mesh, face, build = boundary_system(N)
    at = build()
    assert at.free.size == N == spd.ITERATIVE_ABOVE and built == [N] and not isinstance(at.factor, spd.RepeatedSolve)
    same_bytes(at.fields(strain_of(mesh)), earlier(lambda: build().fields(strain_of(mesh))))
    built.clear()
    mesh, face, build = boundary_system(N + 1)
    above = build()
    assert above.free.size == N + 1 and built == [] and isinstance(above.factor, spd.RepeatedSolve)
    assert e3.CORRECTION_LIMIT == above.factor.correction_limit == 1e-10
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
    # the first solve leaves 1.9e-13 of the load here, near the 1e-13 under which the second is not made: the rounding
    # of another processor may leave it out, and the gates hold either way
    assert len(record["pairs"]) == {"solved": 2, "skipped": 1}[fields["_refinement"]]
    gates("T2 ten-node cube", system, fields, exact, record, face)


def test_t3_a_nearly_incompressible_cube_stops_early_and_one_factorization_serves_every_later_load():
    mesh, face, build = cube(16, poisson_ratio=0.499)
    system = build()
    solver = system.factor
    assert system.free.size == 13_872 and isinstance(solver, spd.RepeatedSolve)
    first = system.fields(strain_of(mesh))
    cap = spd.iteration_cap(13_872)
    stop = spd.first_solve_limit(cap)                                  # the factorization can follow: not the whole cap
    assert (cap, stop) == (2_403, 1_441)
    assert (solver.iterations, solver.iterated, solver.factorizations) == (stop, 0, 1)
    second = system.fields(strain_of(mesh, 3e-3))
    assert (solver.iterations, solver.iterated, solver.factorizations) == (stop, 0, 1)
    old = earlier(build)
    same_bytes(first, old.fields(strain_of(mesh)))                                        # E6
    same_bytes(second, old.fields(strain_of(mesh, 3e-3)))


def test_t3_a_solve_that_takes_most_of_the_cap_has_the_same_bits_with_and_without_the_early_stop():
    """Poisson ratio 0.48: about 830 iterations and a correction of about 1,140, of 2,403."""
    mesh, face, build = cube(16, poisson_ratio=0.48)
    system, whole = build(), build()
    assert system.factor.stop_early is True
    whole.factor.stop_early = False                                    # the solve before the early stop existed
    fields, before = system.fields(strain_of(mesh)), whole.fields(strain_of(mesh))
    same_bytes(fields, before)
    assert system.factor.last == whole.factor.last and system.factor.last["iterations"] > 0.7 * system.factor.last["cap"]
    assert (system.factor.iterated, system.factor.factorizations) == (1, 0)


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


def no_factor(monkeypatch):
    """Every factorization fails: the Cholesky factor refuses the matrix, and SuperLU, to which it then goes, finds it
    singular. Returns the list of what was tried."""
    tried = []

    def refused(fronts, matrix):
        tried.append("Cholesky")
        raise NotPositive("a pivot of the matrix is at rounding level")

    def singular(operator, **options):
        tried.append("SuperLU")
        raise RuntimeError("Factor is exactly singular")
    monkeypatch.setattr(_elimination.Fronts, "factor", refused)
    monkeypatch.setattr(e3, "_scipy_splu", singular)
    return tried


def test_t8_a_factorization_that_raises_at_the_first_solve_is_the_refusal_of_construction(monkeypatch):
    mesh, face, build = cube(16)
    tried = no_factor(monkeypatch)
    with pytest.raises(ValueError, match="^singular supported elastic system$"):
        earlier(build)                                                 # earlier releases: at construction
    system = build()                                                   # now: nothing is factored yet
    monkeypatch.setattr(spd, "iteration_cap", lambda n: 3)
    tried.clear()
    with pytest.raises(ValueError, match="^singular supported elastic system$"):
        system.fields(strain_of(mesh))
    assert tried[0] == "Cholesky" and tried.count("Cholesky") == 1 and set(tried[1:]) == {"SuperLU"}


def test_t8_a_factorization_refused_after_an_iterated_solve_is_attempted_once(monkeypatch):
    """Bonded bodies solve twice a call. The first solve is iterated; the second is not accepted and the
    factorization raises: the call raises that refusal, and the factorization is not tried again."""
    mesh, base, options, strain = two_bodies(16)
    system = e3.ElasticEquilibrium(mesh, bonded_interfaces=BOND, **options)
    attempts, calls = [], []
    inner = spd._iterate

    factor = e3._definite_factor

    def first_only(*args, **kw):
        calls.append(1)
        return inner(*args, **kw) if len(calls) == 1 else None
    tried = no_factor(monkeypatch)
    monkeypatch.setattr(e3, "_definite_factor", lambda operator, dissected: attempts.append(1) or factor(operator, dissected))
    monkeypatch.setattr(spd, "_iterate", first_only)
    with pytest.raises(ValueError, match="^singular supported elastic system$"):
        system.fields(strain)
    assert system.factor.iterated == 1 and attempts == [1] and tried.count("Cholesky") == 1


def test_t9_a_modulus_whose_diagonal_is_below_the_floor_is_not_iterated():
    mesh, face, build = cube(16, youngs_modulus=1e-290)
    system = build()
    solver = system.factor
    assert isinstance(solver, spd.RepeatedSolve) and solver.matrix.diagonal().min() < spd.DIAGONAL_FLOOR
    result = system.fields(strain_of(mesh))
    assert (solver.iterated, solver.iterations, solver.factorizations) == (0, 0, 1)
    same_bytes(result, earlier(build).fields(strain_of(mesh)))


def cantilever(length, elements, **options):
    """A 10 mm square bar of ``length`` held on x = 0: its reach is ``length`` over 10 mm."""
    mesh = box_mesh(length, 0.01, 0.01, elements, 10, 10)
    support, _ = held(mesh.nodes, axis=0)
    support.update(options.pop("more", lambda mesh: {})(mesh))
    return mesh, support, lambda: e3.ElasticEquilibrium(mesh, prescribed_displacement=support,
                                                        body_force_density=(0.0, 0.0, -7.8e4), **STEEL)


def reach_of(mesh, support):
    return e3.support_reach(mesh.nodes, [3 * node + component for node, component in support])


def factored_at_construction(build, monkeypatch):
    built = []
    factor = e3._definite_factor
    with monkeypatch.context() as patch:
        patch.setattr(e3, "_definite_factor", lambda operator, dissected: built.append(operator.shape[0]) or factor(operator, dissected))
        system = build()
    return system, built


def test_t10_a_cantilever_is_entered_at_a_reach_of_3_4_and_factored_at_3_6(monkeypatch):
    assert e3.REACH_LIMIT == 3.5
    mesh, support, build = cantilever(0.034, 34)
    system, built = factored_at_construction(build, monkeypatch)
    reach = reach_of(mesh, support)
    assert abs(reach - 3.4) < 1e-12 and system.free.size == 12_342 > N
    assert built == [] and isinstance(system.factor, spd.RepeatedSolve)
    mesh, support, build = cantilever(0.036, 36)
    system, built = factored_at_construction(build, monkeypatch)
    reach = reach_of(mesh, support)
    assert abs(reach - 3.6) < 1e-12 and system.free.size == 13_068 > N
    assert built == [13_068] and not isinstance(system.factor, spd.RepeatedSolve)
    same_bytes(system.fields(), earlier(build).fields())


def test_t10_a_reach_of_exactly_3_5_is_entered(monkeypatch):
    mesh = box_mesh(3.5, 1.0, 1.0, 35, 10, 10)                         # metres: every coordinate involved is exact
    support, _ = held(mesh.nodes, axis=0)
    assert reach_of(mesh, support) == 3.5
    system = e3.ElasticEquilibrium(mesh, prescribed_displacement=support, **STEEL)
    assert system.free.size > N and isinstance(system.factor, spd.RepeatedSolve)


def test_t10_a_thin_plate_is_factored_when_held_on_an_edge_and_entered_when_held_on_its_face(monkeypatch):
    mesh = box_mesh(0.01, 0.01, 1e-4, 60, 60, 2)
    edge, _ = held(mesh.nodes, axis=0)

    def build():
        return e3.ElasticEquilibrium(mesh, prescribed_displacement=edge, body_force_density=(0.0, 0.0, -7.8e4), **STEEL)
    system, built = factored_at_construction(build, monkeypatch)
    assert system.free.size == 32_940 and built == [32_940] and not isinstance(system.factor, spd.RepeatedSolve)
    same_bytes(system.fields(), earlier(build).fields())
    face, base = held(mesh.nodes)
    on_face = e3.ElasticEquilibrium(mesh, prescribed_displacement=face, **STEEL)
    assert abs(reach_of(mesh, face) - 1.0) < 1e-12 and isinstance(on_face.factor, spd.RepeatedSolve)
    fields, exact, record = observed(on_face, strain_of(mesh))
    gates("T10 plate 100:1 held on its face", on_face, fields, exact, record, base)


def test_t10_a_roller_in_one_component_does_not_shorten_the_reach(monkeypatch):
    def rollers(mesh):                                                 # u_z alone on the far end
        return {(int(i), 2): 0.0 for i in np.flatnonzero(mesh.nodes[:, 0] >= 0.06 - 1e-12)}
    mesh, support, build = cantilever(0.06, 60, more=rollers)
    assert abs(reach_of(mesh, support) - 6.0) < 1e-12                  # u_x and u_y are held at x = 0 alone
    system, built = factored_at_construction(build, monkeypatch)
    assert built == [system.free.size] and not isinstance(system.factor, spd.RepeatedSolve)
    same_bytes(system.fields(), earlier(build).fields())


def test_t10_a_plane_strain_cantilever_is_factored_at_construction(monkeypatch):
    """Two bonded layers, 20 mm long and 1 mm thick, with u_y prescribed on every node and u_x, u_z at
    x = 0 alone: every node has a prescribed component, and the body is still a long cantilever."""
    lower, upper = (box_mesh(0.020, 0.0006, 0.0005, 200, 1, 10) for _ in range(2))
    shift = lower.num_nodes
    faces = {"lower_" + tag: tris for tag, tris in lower.tagged_faces.items()}
    faces.update({"upper_" + tag: tris + shift for tag, tris in upper.tagged_faces.items()})
    mesh = Mesh3D(np.vstack([lower.nodes, upper.nodes + [0, 0, 0.0005]]), np.vstack([lower.tets, upper.tets + shift]),
                  regions=np.repeat([0, 1], [lower.num_tets, upper.num_tets]), region_names=["lower", "upper"],
                  tagged_faces=faces)
    one_of_each = np.unique(mesh.nodes, axis=0, return_index=True)[1]              # one node of each tied pair
    support = {(int(node), 1): 0.0 for node in one_of_each}
    support.update({(int(node), axis): 0.0 for node in one_of_each[mesh.nodes[one_of_each, 0] == 0] for axis in (0, 2)})
    assert abs(reach_of(mesh, support) - 0.020 / 0.0006) < 1e-9                    # 33: the width is the smallest extent

    def build():
        return e3.ElasticEquilibrium(mesh, prescribed_displacement=support, bonded_interfaces=BOND,
                                     youngs_modulus={"lower": 70e9, "upper": 110e9}, poisson_ratio=0.3)
    system, built = factored_at_construction(build, monkeypatch)
    assert system.free.size > N and built == [system.free.size] and not isinstance(system.factor, spd.RepeatedSolve)
    strain = np.where(mesh.regions == 0, 8e-6, 20e-6) * 40.0
    same_bytes(system.fields(strain), earlier(build).fields(strain))


def test_t10_the_reach_on_exact_inputs():
    nodes = np.array([[0.0, 0.0, 0.0], [4.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 1.0], [4.0, 2.0, 1.0], [1.0, 0.0, 0.0]])

    def dofs(*held, components=(0, 1, 2)):
        return [3 * node + component for node in held for component in components]
    assert e3.support_reach(nodes, dofs(0)) == np.sqrt(21.0)                   # the far corner, over the extent 1
    assert e3.support_reach(nodes, dofs(0, 4)) == np.sqrt(5.0)                 # (4, 0, 0), from the held (4, 2, 1)
    assert e3.support_reach(2.0 * nodes, dofs(0)) == np.sqrt(21.0)             # a ratio: the unit does not matter
    assert e3.support_reach(nodes[:, [2, 0, 1]], dofs(0)) == np.sqrt(21.0)
    mixed = dofs(0) + dofs(4, components=(2,))                                 # z also at the far corner: x and y decide
    assert e3.support_reach(nodes, mixed) == np.sqrt(21.0)
    assert e3.support_reach(nodes, dofs(0, components=(0, 1)) + dofs(4, components=(2,))) == np.sqrt(21.0)
    assert e3.support_reach(nodes, dofs(0, 4, components=(0, 1))) == np.inf    # z is prescribed nowhere
    assert e3.support_reach(nodes, []) == np.inf
    assert e3.support_reach(nodes * [1.0, 1.0, 0.0], dofs(0)) == np.inf        # no thickness


def with_parts(n, parts):
    """An n^3 cube of 10 mm held on z = 0, plus tetrahedra given by the coordinates of their four vertices;
    a vertex that coincides with a node of the mesh so far is that node."""
    cube_mesh = box_mesh(0.01, 0.01, 0.01, n, n, n)
    nodes, tets = [tuple(point) for point in cube_mesh.nodes], [tuple(tet) for tet in cube_mesh.tets]
    index = {tuple(np.round(point, 12)): i for i, point in enumerate(nodes)}
    for part in parts:
        ids = []
        for point in part:
            key = tuple(np.round(point, 12))
            if key not in index:
                index[key] = len(nodes)
                nodes.append(tuple(point))
            ids.append(index[key])
        a, b, c, d = (np.array(nodes[i]) for i in ids)
        if np.dot(np.cross(b - a, c - a), d - a) < 0:
            ids[2], ids[3] = ids[3], ids[2]
        tets.append(tuple(ids))
    mesh = Mesh3D(np.array(nodes), np.array(tets))
    support, face = held(mesh.nodes)
    return mesh, support, face


L, H = 0.01, 0.01 / 16
PARTS = {
    "one node": [[(L, L, L), (L + H, L, L), (L, L + H, L), (L, L, L + H)]],
    "one edge": [[(L, L, L), (L - H, L, L), (L, L + H, L + H), (L - H / 2, L + H, L + 2 * H)]],
    "a ring of edge hinges": [[(L, L, L), (L - H, L, L), (L - H / 2, L + H, L + H), (L - H / 2, L + 2 * H, L + H)],
                              [(L, 0.0, L), (L - H, 0.0, L), (L - H / 2, L + H, L + H), (L - H / 2, L + 2 * H, L + H)]],
}
THREE_NODES = [[(0.0, 0.0, L), (L, 0.0, L), (0.0, L, L), (L / 4, L / 4, 1.5 * L)]]       # three corners of the top face


def not_set_up(monkeypatch):
    """A list that receives an entry whenever the iteration is set up for an operator."""
    seen = []

    class Recorded(spd.RepeatedSolve):
        def __init__(self, *args, **options):
            seen.append(1)
            super().__init__(*args, **options)
    monkeypatch.setattr(spd, "RepeatedSolve", Recorded)
    return seen


def outcome(build, load):
    """What the call does: the exception with its moment, or the bytes of the fields."""
    try:
        system = build()
    except Exception as refusal:
        return "construction", type(refusal).__name__, str(refusal)
    try:
        fields = system.fields(*load)
    except Exception as refusal:
        return "solve", type(refusal).__name__, str(refusal)
    return tuple(fields[key].tobytes() for key in FIELDS)


HINGE_LOADS = ["thermal strain, none in the part", "thermal strain in the part too", "body force"]


def free_parts(free):
    """The refusal of a supported component whose parts can still move by ``free`` rigid motions."""
    return ("construction", "ValueError", f"component 0 has unconstrained rigid-body modes: {free} free "
            f"motion{'' if free == 1 else 's'} of parts that meet the rest only along a line or at a point")


@pytest.mark.parametrize("part", PARTS)
def test_t11_a_part_on_a_hinge_is_refused_at_construction_unless_held(monkeypatch, part):
    hinge_case(monkeypatch, part, HINGE_LOADS[0])


if FULL:                                                                 # the other two loads: main tier
    @pytest.mark.parametrize("part", PARTS)
    @pytest.mark.parametrize("load", HINGE_LOADS[1:])
    def test_t11_a_part_on_a_hinge_under_the_other_loads(monkeypatch, part, load):
        hinge_case(monkeypatch, part, load)


def hinge_case(monkeypatch, part, load):
    mesh, support, _ = with_parts(16, PARTS[part])
    extra = len(PARTS[part])
    strain = np.r_[np.full(mesh.num_tets - extra, 1e-3), np.full(extra, 1e-3 if "too" in load else 0.0)]
    options = dict(STEEL, prescribed_displacement=support, body_force_density=(0.0, 3e4, -7.8e4) if load == "body force" else None)

    def build():
        return e3.ElasticEquilibrium(mesh, **options)
    assert e3.rigid_bodies(mesh) == 1 + extra and 3 * mesh.num_nodes - len(support) > N
    set_up = not_set_up(monkeypatch)
    now = outcome(build, () if load == "body force" else (strain,))
    assert set_up == []
    assert now == earlier(lambda: outcome(build, () if load == "body force" else (strain,)))
    if part == "one node":                                               # three rotations free
        assert now == free_parts(3)
    elif part == "one edge":                                             # the turn about the edge is free
        assert now == free_parts(1)
    else:                                                                # two parallel hinges apart hold both parts
        assert now[0] != "construction"


def test_t11_a_ten_node_part_on_one_node_is_refused_at_construction(monkeypatch):
    linear, support, _ = with_parts(8, [[(L, L, L), (L + 2 * H, L, L), (L, L + 2 * H, L), (L, L, L + 2 * H)]])
    mesh = QuadraticMesh3D.from_mesh(linear)
    support, _ = held(mesh.nodes)

    def build():
        return QuadraticEquilibrium(mesh, prescribed_displacement=support, body_force_density=(0.0, 3e4, -7.8e4), **STEEL)
    assert e3.rigid_bodies(mesh) == 2 and 3 * mesh.num_nodes - len(support) > N
    set_up = not_set_up(monkeypatch)
    now = outcome(build, ())
    assert set_up == []
    assert now == earlier(lambda: outcome(build, ()))
    assert now == free_parts(3)


def test_t11_a_part_meeting_the_rest_in_three_separate_nodes_is_entered_and_meets_the_gates():
    mesh, support, face = with_parts(16, THREE_NODES)
    assert e3.rigid_bodies(mesh) == 1                                    # joined by the three common nodes
    system = e3.ElasticEquilibrium(mesh, prescribed_displacement=support, **STEEL)
    fields, exact, record = observed(system, np.r_[strain_of(box_mesh(0.01, 0.01, 0.01, 16, 16, 16)), 1e-3])
    gates("T11 a part on three nodes", system, fields, exact, record, face)


def test_t11_snapshots_of_a_part_on_one_node_raise_before_the_first_snapshot():
    from galerkin._solid_elasticity3d import thermoelastic_snapshots
    mesh, support, _ = with_parts(16, PARTS["one node"])

    def first():
        snapshots = thermoelastic_snapshots(mesh, iter([np.full(mesh.num_nodes, 340.0)]), stress_free_temperature=300.0,
                                            linear_expansion_coefficient=1.2e-5, prescribed_displacement=support, **STEEL)
        return next(snapshots)
    for call in (first, lambda: earlier(first)):
        with pytest.raises(ValueError, match=f"^{re.escape(free_parts(3)[2])}$"):
            call()


def test_t11_bonded_bodies_and_ten_node_elements_are_one_rigid_body_each():
    mesh, base, options, _ = two_bodies(16)
    tied = e3.ElasticEquilibrium(mesh, bonded_interfaces=BOND, **options)
    assert isinstance(tied.factor, spd.RepeatedSolve)
    assert e3.rigid_bodies(mesh) == 2 and e3.rigid_bodies(mesh, tied.dofs[::3] // 3) == 1      # two bodies, one when tied
    assert e3.rigid_bodies(QuadraticMesh3D.from_mesh(box_mesh(1.0, 1.0, 1.0, 3, 3, 3))) == 1
    h = L / 2                                                            # an edge of the 2^3 cube
    edge, _, _ = with_parts(2, [[(L, L, L), (L - h, L, L), (L, L + h, L + h), (L - h / 2, L + h, L + 2 * h)]])
    ten_node = QuadraticMesh3D.from_mesh(edge)
    shared = np.intersect1d(ten_node.tets[-1], ten_node.tets[:-1])
    assert len(shared) == 3                                              # two corners and their midside node: one line
    assert e3.rigid_bodies(edge) == 2 and e3.rigid_bodies(ten_node) == 2
    node, _, _ = with_parts(2, PARTS["one node"])
    assert e3.rigid_bodies(node) == 2 and e3.rigid_bodies(QuadraticMesh3D.from_mesh(node)) == 2
    assert e3.rigid_bodies(with_parts(2, THREE_NODES)[0]) == 1


def test_t11_collinearity_on_exact_inputs():
    line = np.array([[0.0, 0.0, 0.0], [1.0, 2.0, 3.0], [2.0, 4.0, 6.0], [-1.0, -2.0, -3.0]])
    assert not e3._not_collinear(line) and not e3._not_collinear(line[:2]) and not e3._not_collinear(line[[0, 0, 0]])
    assert e3._not_collinear(np.vstack([line, [[0.0, 1.0, 0.0]]]))
    assert e3._not_collinear(np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.5, 1e-7, 0.0]]))       # 1e-7 of the length
    assert not e3._not_collinear(np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.5, 1e-9, 0.0]]))   # 1e-9: counted as a line
    assert e3._not_collinear(1e-6 * np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.5, 1e-7, 0.0]]))
    short_first = np.array([[0.0, 0.0, 0.0], [1e-9, 0.0, 0.0], [1.0, 0.0, 0.0], [0.5, 1e-9, 0.0]])
    assert not e3._not_collinear(short_first)                           # measured along the longest offset, not the first
    assert e3._not_collinear(short_first + [0.0, 0.0, 0.0]) is False
    assert e3._not_collinear(np.array([[0.0, 0.0, 0.0], [1e-9, 0.0, 0.0], [1.0, 0.0, 0.0], [0.5, 1e-7, 0.0]]))


def test_t11_the_count_of_rigid_parts_does_not_depend_on_the_order_of_nodes_and_elements():
    rng = np.random.default_rng(7)
    h = L / 4                                                            # the spacing of a 4^3 cube
    ring = [[(L, L, L), (L - h, L, L), (L - h / 2, L + h, L + h), (L - h / 2, L + 2 * h, L + h)],
            [(L, 0.0, L), (L - h, 0.0, L), (L - h / 2, L + h, L + h), (L - h / 2, L + 2 * h, L + h)]]
    for parts, expected in ((PARTS["one node"], 2), (ring, 3), (THREE_NODES, 1)):
        mesh, _, _ = with_parts(4, parts)
        assert e3.rigid_bodies(mesh) == expected
        order = rng.permutation(mesh.num_nodes)
        new_index = np.empty(mesh.num_nodes, dtype=int)
        new_index[order] = np.arange(mesh.num_nodes)
        shuffled = Mesh3D(mesh.nodes[order], new_index[mesh.tets][rng.permutation(mesh.num_tets)])
        assert e3.rigid_bodies(shuffled) == expected
    doubled = Mesh3D(np.vstack([mesh.nodes, mesh.nodes[:1]]), mesh.tets)             # a node no element uses
    assert e3.rigid_bodies(doubled) == 1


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
    assert list(PARTS) == ["one node", "one edge", "a ring of edge hinges"] and len(HINGE_LOADS) == 3


if FULL:
    @pytest.mark.parametrize("name", LARGE)
    def test_the_large_cases_meet_the_gates(name):
        build, unknowns = LARGE[name]
        system, support, load = build()
        assert system.free.size == unknowns
        fields, exact, record = observed(system, *load)
        gates(name, system, fields, exact, record, support)
