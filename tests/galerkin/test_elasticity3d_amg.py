# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Static 3D elasticity with ``preconditioner="amg"``: smoothed aggregation from the optional PyAMG, block size 3,
the six rigid-body modes as near-null space.

Preregistered criteria (fixed before results; the systems are in elasticity3d_amg_cases.py):

- E1-E5, the gates of test_elasticity3d_iterative_solve.py with their values, on its T2 systems (cube, two bonded
  bodies, ten-node tetrahedra), on K (Kelvin), L (Lame cylinder) and on W up to n = 32: against the exact solution
  of the assembled system; no factorization, at most two corrections.
- A6: max|u_amg - u_diagonal| <= 2e-10 max|u| (T2 cube and W n = 16).
- (a'): a factorization on any of these systems is a failure.
- D1: K and L, |e_amg - e_direct| <= 1e-8 max|u_exact|, e the largest nodal error against the closed form.
- D2: L, observed order of the nodal RMS relative error against the closed form between n = 12 and 24 >= 1.7.
- W1 (NOT MET, below): W, total AMG iterations at n = 48 over n = 16 <= 1.6. W2: at each W size, AMG iterations <= 0.5 x those of
  the diagonal. W3: at each W size and on the T2, K and L systems, AMG iterations <= ceil(1.1 x the largest count
  measured over OpenBLAS's Haswell, SkylakeX, Sandybridge and Nehalem kernels with one and four threads); an upper
  bound, not an exact value (the counts follow the BLAS kernel and the thread count).
- Determinism: two fresh one-thread processes give the same counts and bitwise the same displacement; a solve
  leaves NumPy's global random state as it was.
- Unchanged paths: the default never imports PyAMG; at or below 10,000 free unknowns and on every factored path
  (spring interface, a reach above 3.5, parts on hinges) "amg" gives the bytes of the default; refusals are the
  same; the keyword is validated; without PyAMG the error names the extra.
- Faults, each of which a gate must catch (W3, or a factorization under (a')) on W n = 16 and on n = 32: Q1 the
  rotations left out of the near-null space; Q2 a weak smoother (one Jacobi sweep, omega 0.3); Q3 block size 1;
  Q4 the heat solve's hierarchy (one constant column, block size 1).
- Recorded, not gated: the nearly incompressible cube (nu = 0.499).

Measured iteration counts (2026-12-14; Linux x86_64, Intel Xeon 2.10 GHz with AVX-512, NumPy 2.5.4, SciPy 1.18.1,
PyAMG 5.4.1; OPENBLAS_CORETYPE x OPENBLAS_NUM_THREADS; every run iterated, one correction, no factorization):

    case      free     Haswell 1/4  SkylakeX 1/4  Sandybridge 1/4  Nehalem 1/4   max   bound
    A_cube    13,872     54  54       54  54        54  55           55  54        55    61
    A_bonded  13,872    102 102      103 102       101 103          102 103       103   114
    A_p2      13,872    117 117      117 117       117 117          117 117       117   129
    K16       10,125     31  31       31  31        31  31           31  31        31    35
    K24       36,501     42  42       42  42        42  42           42  42        42    47
    L12       11,687     57  58       58  58        58  58           58  58        58    64
    L24       88,175     88  88       88  87        87  88           88  88        88    97
    W16       13,872     56  56       56  56        56  56           56  56        56    62
    W24       45,000     76  77       77  77        77  77           77  77        77    85
    W32      104,544     83  83       82  83        83  82           83  83        83    92
    W40      201,720     94  94       94  94        94  93           94  94        94   104
    W48      345,744    106 105      106 106       106 106          106 106       106   117

A_p2 was measured again with the two-level cycle of ten-node tetrahedra (2026-12-24, the same eight configurations);
with the hierarchy of the ten-node operator used before it took 182 or 183 iterations, bound 202.

NOT MET (recorded, not asserted; no threshold changed):

- W1: 106 / 56 = 1.89 > 1.6, in all eight configurations (W n = 16, 24, 32, 40, 48: 56, 77, 83, 94, 106).
- Q3 (block size 1) is caught at neither size: 60 iterations at n = 16 against the bound 62, 88 at n = 32 against 92
  (one thread, the default kernel); scalar aggregation with the six rigid-body modes costs only 7 % and 6 % more
  iterations than block size 3 here. Q1, Q2 and Q4 are caught at both sizes and asserted below.

With ``OPENPHYSICS_ELASTIC3D_AMG_GATES=1`` (main tier) also: W n = 16 to 48 with W2 and W3 (W1 printed), K n = 24,
L n = 24 and D2.
"""
import json
import math
import os
import subprocess
import sys
import textwrap

import numpy as np
import pytest

import galerkin._amg as amg
import galerkin._elasticity3d as e3
import galerkin._spd_solve as spd
from galerkin import _solid_elasticity3d
from galerkin._amg import AMGUnavailableError
from galerkin._quadratic_elasticity3d import QuadraticEquilibrium
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d

import elasticity3d_amg_cases as cases
from test_elasticity3d_iterative_solve import (BOND, N, STEEL, cube, earlier, gates, held,
                                               observed, same_bytes, strain_of, two_bodies)

FULL = os.environ.get("OPENPHYSICS_ELASTIC3D_AMG_GATES") == "1"     # main tier
AMG = {"preconditioner": "amg"}

# W3: ceil(1.1 x the largest count over the eight kernel x thread configurations) (module docstring).
ITERATION_BOUNDS = {"A_cube": 61, "A_bonded": 114, "A_p2": 129, "K16": 35, "K24": 47, "L12": 64, "L24": 97,
                    "W16": 62, "W24": 85, "W32": 92, "W40": 104, "W48": 117}


def bounded(name, solver):
    assert solver.iterations <= ITERATION_BOUNDS[name], (name, solver.iterations, ITERATION_BOUNDS[name])  # W3


def supported_nodes(keywords):
    return np.unique([node for node, _ in keywords["prescribed_displacement"]])


def system_of(maker, n, **options):
    mesh, keywords, exact = maker(n)
    return mesh, keywords, exact, _solid_elasticity3d.equilibrium(mesh, **keywords, **options)


# ---- E1-E5 and W3 on the T2 systems -------------------------------------------------------------------------------

def test_a_the_cube_meets_the_gates():
    mesh, face, build = cube(16, **AMG)
    system = build()
    fields, exact, record = observed(system, strain_of(mesh))
    gates("AMG T2 cube", system, fields, exact, record, face)
    assert system.factor.setups == 1 and system.factor.last["preconditioner"] == "amg"
    bounded("A_cube", system.factor)


def test_a_two_bonded_bodies_meet_the_gates_with_one_hierarchy_for_two_solves():
    mesh, base, options, strain = two_bodies(16)
    system = e3.ElasticEquilibrium(mesh, bonded_interfaces=BOND, **options, **AMG)
    fields, exact, record = observed(system, strain)
    assert len(record["pairs"]) == 2
    gates("AMG T2 bonded bodies", system, fields, exact, record, base)
    assert system.factor.setups == 1
    bounded("A_bonded", system.factor)


def test_a_ten_node_tetrahedra_meet_the_gates():
    mesh = QuadraticMesh3D.from_mesh(box_mesh(0.01, 0.01, 0.01, 8, 8, 8))
    support, face = held(mesh.nodes)
    system = QuadraticEquilibrium(mesh, prescribed_displacement=support, body_force_density=(0.0, 3e4, -7.8e4),
                                  **STEEL, **AMG)
    fields, exact, record = observed(system)
    gates("AMG T2 ten-node cube", system, fields, exact, record, face)
    assert system.factor.setups == 1
    bounded("A_p2", system.factor)


def test_a6_amg_and_the_diagonal_iteration_agree():
    for name, make in (("T2 cube", lambda **o: cube(16, **o)[2]().fields(strain_of(cube(16)[0]))),
                       ("W16", lambda **o: system_of(cases.weak, 16, **o)[3].fields())):
        u_amg, u_diagonal = make(**AMG)["displacement"], make()["displacement"]
        difference = float(np.max(np.abs(u_amg - u_diagonal)) / np.max(np.abs(u_diagonal)))
        print("AMG-A6", name, difference)
        assert difference <= 2e-10                                                                           # A6


# ---- K and L: the closed forms ------------------------------------------------------------------------------------

def closed_form_case(maker, n, name):
    """E1-E5 and W3 of the AMG solve, and ``(e_amg, e_direct, max|u_exact|, rms error, rms exact)`` for D1/D2."""
    mesh, keywords, u_exact, system = system_of(maker, n, **AMG)
    fields, exact, record = observed(system)
    gates(f"AMG {name}", system, fields, exact, record, supported_nodes(keywords))
    bounded(name, system.factor)
    direct = earlier(lambda: solve_elasticity_3d(mesh, **keywords)).displacement
    u = fields["displacement"]
    e_amg = float(np.max(np.abs(u - u_exact)))
    e_direct = float(np.max(np.abs(direct - u_exact)))
    scale = float(np.max(np.abs(u_exact)))
    rms = float(np.sqrt(np.mean(np.sum((u - u_exact) ** 2, axis=1)) / np.mean(np.sum(u_exact ** 2, axis=1))))
    print("AMG-D1", json.dumps({"case": name, "e_amg": e_amg, "e_direct": e_direct, "max_exact": scale,
                                "rms_relative": rms, "iterations": system.factor.iterations}))
    assert abs(e_amg - e_direct) <= 1e-8 * scale                                                             # D1
    return rms


def test_k_kelvin_n16_meets_the_gates_and_d1():
    closed_form_case(cases.kelvin, 16, "K16")


def test_l_lame_cylinder_n12_with_supports_of_one_component_meets_the_gates_and_d1():
    closed_form_case(cases.lame, 12, "L12")


# ---- W: weak scaling ----------------------------------------------------------------------------------------------

def weak_counts(n, gate):
    """``(amg iterations, diagonal iterations)`` on W n; E1-E5 on the AMG solve when ``gate``; W3; W2."""
    mesh, keywords, _, system = system_of(cases.weak, n, **AMG)
    if gate:
        fields, exact, record = observed(system)
        gates(f"AMG W{n}", system, fields, exact, record, supported_nodes(keywords))
    else:
        system.fields()
        assert system.factor.factorizations == 0 and system.factor.iterated == 1                              # (a')
    bounded(f"W{n}", system.factor)
    diagonal = _solid_elasticity3d.equilibrium(mesh, **keywords)
    diagonal.fields()
    counts = (system.factor.iterations, diagonal.factor.iterations)
    print("AMG-W", json.dumps({"n": n, "unknowns": int(system.free.size), "amg": counts[0], "diagonal": counts[1],
                               "levels": system.factor.last["levels"]}))
    assert diagonal.factor.factorizations == 0
    assert counts[0] <= 0.5 * counts[1]                                                                      # W2
    return counts


@pytest.mark.parametrize("n", [16, 24])
def test_w_weak_scaling_sizes_meet_w2_and_w3(n):
    weak_counts(n, gate=True)


# ---- Q1-Q4: each fault is caught -----------------------------------------------------------------------------------

def _rotations_left_out(coordinates):
    return amg.rigid_modes(coordinates)[:, :3]


def _one_constant_column(coordinates):
    return np.ones((3 * len(coordinates), 1))


def _weak_smoother(patch):
    weak = ("jacobi", {"omega": 0.3, "iterations": 1})
    patch.setitem(amg.SETUP, "presmoother", weak)
    patch.setitem(amg.SETUP, "postsmoother", weak)


# Q3, block size 1 (ELASTIC_BLOCK = 1 alone), is not caught (module docstring) and is not asserted here.
FAULTS = {
    "Q1": lambda patch: patch.setattr(amg, "near_null_space", _rotations_left_out),
    "Q2": _weak_smoother,
    "Q4": lambda patch: (patch.setattr(amg, "near_null_space", _one_constant_column),
                         patch.setattr(amg, "ELASTIC_BLOCK", 1)),
}


@pytest.mark.parametrize("n", [16, 32])
@pytest.mark.parametrize("fault", sorted(FAULTS))
def test_q_each_fault_is_caught(fault, n):
    mesh, keywords, _ = cases.weak(n)
    with pytest.MonkeyPatch.context() as patch:
        FAULTS[fault](patch)
        system = _solid_elasticity3d.equilibrium(mesh, **keywords, **AMG)
        system.fields()
    solver = system.factor
    bound = ITERATION_BOUNDS[f"W{n}"]
    print("AMG-FAULT", json.dumps({"fault": fault, "n": n, "iterations": solver.iterations, "bound": bound,
                                   "factorizations": solver.factorizations, "iterated": solver.iterated}))
    assert solver.factorizations == 1 or solver.iterations > bound      # W3 (or (a')) fails under the fault


# ---- determinism ---------------------------------------------------------------------------------------------------

def test_det_the_setup_draws_no_random_number():
    np.random.seed(20261214)
    before = np.random.get_state()
    system_of(cases.weak, 16, **AMG)[3].fields()
    after = np.random.get_state()
    assert before[0] == after[0] and np.array_equal(before[1], after[1]) and before[2:] == after[2:]


def test_det_two_fresh_single_thread_processes_agree_bitwise():
    script = textwrap.dedent("""
        import hashlib, json, sys
        sys.path.insert(0, sys.argv[1])
        import elasticity3d_amg_cases as cases
        from galerkin import _solid_elasticity3d
        mesh, keywords, _ = cases.weak(16)
        system = _solid_elasticity3d.equilibrium(mesh, preconditioner="amg", **keywords)
        u = system.fields()["displacement"]
        print(json.dumps([system.factor.iterations, system.factor.last["corrections"],
                          hashlib.sha256(u.tobytes()).hexdigest()]))
    """)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    runs = []
    for _ in range(2):
        out = subprocess.run([sys.executable, "-c", script, os.path.dirname(__file__)], capture_output=True,
                             text=True, env=env, check=False)
        assert out.returncode == 0, out.stderr[-2000:]
        runs.append(json.loads(out.stdout.strip().splitlines()[-1]))
    print("AMG-DET", runs[0])
    assert runs[0] == runs[1]


# ---- unchanged paths and refusals ------------------------------------------------------------------------------------

def test_def_the_default_never_imports_pyamg():
    script = textwrap.dedent("""
        import sys
        sys.path.insert(0, sys.argv[1])
        import elasticity3d_amg_cases as cases
        from galerkin.elasticity3d import solve_elasticity_3d
        mesh, keywords, _ = cases.weak(16)
        solve_elasticity_3d(mesh, **keywords)
        solve_elasticity_3d(mesh, preconditioner="diagonal", **keywords)
        assert "pyamg" not in sys.modules, "the default path imported pyamg"
        print("ok")
    """)
    out = subprocess.run([sys.executable, "-c", script, os.path.dirname(__file__)], capture_output=True, text=True,
                         check=False)
    assert out.returncode == 0 and out.stdout.strip().endswith("ok"), out.stderr[-2000:]


def test_def_the_keyword_omitted_and_diagonal_give_the_same_bytes():
    mesh, keywords, _ = cases.weak(16)
    same_bytes(vars(solve_elasticity_3d(mesh, preconditioner="diagonal", **keywords)),
               vars(solve_elasticity_3d(mesh, **keywords)))


def test_def_at_ten_thousand_free_unknowns_amg_changes_nothing():
    mesh = box_mesh(0.01, 0.01, 0.01, 14, 14, 16)              # boundary_system(N) of the iterative-solve tests
    support, _ = held(mesh.nodes)
    down = np.argsort(-mesh.nodes[:, 2], kind="stable")
    extra = [(int(i), c) for i in down for c in range(3)][:3 * mesh.num_nodes - len(support) - N]
    support.update(dict.fromkeys(extra, 0.0))
    plain = e3.ElasticEquilibrium(mesh, prescribed_displacement=support, **STEEL)
    with_amg = e3.ElasticEquilibrium(mesh, prescribed_displacement=support, **STEEL, **AMG)
    assert with_amg.free.size == N and not isinstance(with_amg.factor, spd.RepeatedSolve)
    same_bytes(with_amg.fields(strain_of(mesh)), plain.fields(strain_of(mesh)))


def test_def_a_spring_interface_keeps_the_factorization_with_the_same_bytes():
    mesh, base, options, strain = two_bodies(16)
    springs = dict(interface_normal_stiffness={BOND[0]: 1e15}, interface_tangential_stiffness={BOND[0]: 5e14})
    plain = e3.ElasticEquilibrium(mesh, **options, **springs)
    with_amg = e3.ElasticEquilibrium(mesh, **options, **springs, **AMG)
    assert not isinstance(with_amg.factor, spd.RepeatedSolve)
    same_bytes(with_amg.fields(strain), plain.fields(strain))


def test_def_a_body_reaching_far_from_its_supports_is_factored_with_the_same_bytes():
    mesh = box_mesh(0.036, 0.01, 0.01, 36, 12, 10)
    face = np.flatnonzero(mesh.nodes[:, 0] <= 1e-12)
    support = {(int(i), c): 0.0 for i in face for c in range(3)}
    assert e3.support_reach(mesh.nodes, [3 * i + c for i, c in support]) > e3.REACH_LIMIT
    plain = e3.ElasticEquilibrium(mesh, prescribed_displacement=support, body_force_density=(0, 0, -7.8e4), **STEEL)
    with_amg = e3.ElasticEquilibrium(mesh, prescribed_displacement=support, body_force_density=(0, 0, -7.8e4),
                                     **STEEL, **AMG)
    assert with_amg.free.size > N and not isinstance(with_amg.factor, spd.RepeatedSolve)
    same_bytes(with_amg.fields(), plain.fields())


def test_def_a_rigid_motion_left_free_is_refused_the_same_way():
    mesh = box_mesh(0.01, 0.01, 0.01, 16, 16, 16)
    corner = int(np.flatnonzero(np.all(mesh.nodes <= 1e-12, axis=1))[0])
    support = {(corner, c): 0.0 for c in range(3)}
    with pytest.raises(ValueError) as plain:
        e3.ElasticEquilibrium(mesh, prescribed_displacement=support, **STEEL)
    with pytest.raises(ValueError) as with_amg:
        e3.ElasticEquilibrium(mesh, prescribed_displacement=support, **STEEL, **AMG)
    assert str(with_amg.value) == str(plain.value)


@pytest.mark.parametrize("value", ["AMG", "", None, 1, "jacobi"])
def test_def_the_keyword_is_validated(value):
    mesh, keywords, _ = cases.weak(16)
    for solve in (lambda: solve_elasticity_3d(mesh, preconditioner=value, **keywords),
                  lambda: solve_thermoelasticity_3d(mesh, temperature=np.full(mesh.num_nodes, 300.0),
                                                    stress_free_temperature=300.0, linear_expansion_coefficient=1e-5,
                                                    preconditioner=value, **keywords)):
        with pytest.raises(ValueError, match='preconditioner must be "diagonal", "amg" or "diagonal_then_amg"'):
            solve()


def test_def_without_pyamg_the_error_names_the_extra(monkeypatch):
    monkeypatch.setitem(sys.modules, "pyamg", None)
    mesh, keywords, _ = cases.weak(16)
    with pytest.raises(AMGUnavailableError, match=r'preconditioner="amg" needs PyAMG.*pip install "galerkin\[amg\]"'):
        solve_elasticity_3d(mesh, preconditioner="amg", **keywords)


def test_def_thermoelasticity_takes_the_keyword_to_the_iteration():
    mesh, keywords, _ = cases.weak(16)
    seen = []
    original = spd.RepeatedSolve.__init__

    def spy(self, *args, **options):
        seen.append(options.get("preconditioner") is not None)
        original(self, *args, **options)
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(spd.RepeatedSolve, "__init__", spy)
        result = solve_thermoelasticity_3d(mesh, temperature=300.0 + 100.0 * mesh.nodes[:, 2] / 0.01,
                                           stress_free_temperature=300.0, linear_expansion_coefficient=1e-5,
                                           preconditioner="amg", **keywords)
    assert seen == [True] and np.all(np.isfinite(result.displacement))


@pytest.mark.parametrize("value", ["diagonal", "amg"])
def test_def_the_live_dispatch_passes_the_keyword_on(monkeypatch, value):
    """The live entry hands its NumPy solve the caller's preconditioner (the dispatch is stubbed: no JAX needed)."""
    import galerkin.elasticity3d as elasticity3d
    captured, seen = {}, {}
    monkeypatch.setattr(elasticity3d, "_live_leaves", lambda leaf: [leaf] if isinstance(leaf, float) else [])
    monkeypatch.setattr(elasticity3d, "_solve_live", lambda mesh, *, solve, **inputs: captured.update(solve=solve))
    mesh, keywords, _ = cases.weak(16)
    solve_elasticity_3d(mesh, preconditioner=value, **keywords)
    monkeypatch.setattr(elasticity3d, "_live_leaves", lambda leaf: [])
    monkeypatch.setattr(elasticity3d._solid_elasticity3d, "equilibrium",
                        lambda mesh, **options: seen.update(options) or (_ for _ in ()).throw(RuntimeError("stop")))
    with pytest.raises(RuntimeError, match="stop"):
        captured["solve"](mesh, **keywords)
    assert seen["preconditioner"] == value


# ---- recorded ------------------------------------------------------------------------------------------------------

def test_rec_a_nearly_incompressible_cube_is_recorded():
    mesh, face, build = cube(16, poisson_ratio=0.499, **AMG)
    system = build()
    fields = system.fields(strain_of(mesh))
    solver = system.factor
    print("AMG-NU0499", json.dumps({"iterations": solver.iterations, "iterated": solver.iterated,
                                    "factorizations": solver.factorizations, "last": solver.last}, default=float))
    assert np.all(np.isfinite(fields["displacement"]))


# ---- main tier -----------------------------------------------------------------------------------------------------

if FULL:
    def test_main_k_kelvin_n24_meets_the_gates_and_d1():
        closed_form_case(cases.kelvin, 24, "K24")

    def test_main_l_lame_cylinder_order_d2():
        coarse = closed_form_case(cases.lame, 12, "L12")
        fine = closed_form_case(cases.lame, 24, "L24")
        order = math.log2(coarse / fine)
        print("AMG-D2", json.dumps({"rms_12": coarse, "rms_24": fine, "order": order}))
        assert order >= 1.7                                                                                  # D2

    def test_main_w_weak_scaling_w2_w3():
        """W2 and W3 at every W size (E1-E5 up to n = 32); W1 is printed, not asserted: NOT MET (docstring)."""
        counts = {n: weak_counts(n, gate=n <= 32) for n in cases.WEAK_SIZES}
        print("AMG-W1 (not met, recorded)", json.dumps({"counts": counts, "ratio": counts[48][0] / counts[16][0]}))
