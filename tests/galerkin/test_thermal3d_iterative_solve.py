# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady 3D heat above 10,000 free unknowns: conjugate gradients, then symmetric-mode SuperLU.

Registered before the implementation (2026-11-29). At or below ``N* = 10,000`` free unknowns
``solve_steady_heat_3d`` keeps the direct solve of earlier releases (``spsolve``), bit for bit.
Above it the free block is solved by Jacobi-preconditioned conjugate gradients to a relative
residual of 1e-13 within ``ceil(100 n^(1/3))`` iterations; when the cap is reached, or the
residual on the free rows exceeds 1e-12 in the solver's own measure, SuperLU solves the block
in symmetric mode. The checks here run on structured box meshes (no mesher):

- T1 the boundary: 10,000 free unknowns take the direct solve and equal it bit for bit; 10,001
  take the iterative path.
- T2 just above the boundary, against today's direct solve of the same system:
  G1 max|T - T_direct| <= 1e-10 (T_max - T_min); G2 the free residual measure <= 1e-12;
  G3 relative_conservation_residual <= 1e-12; G4 each heat rate by boundary within
  1e-10 of the sum of the absolute nodal rates. No fallback.
- T3 a cap of one iteration takes the fallback, and the result passes G1-G4. The cap is forced
  because no document was found that reaches it by itself. Tried (iterations of the cap): card 1
  at 9.7 um with a conductivity contrast of 1e5 and 1e8 (364 and 363 of 3,028); a layer stack at
  12 um with an oxide one element through, 0.5 and 0.05 um (379 and 388 of 3,049); card 1 held
  only by convection on z0 at h = 1e6, 1e4, 10, 1e-3 and 1e-6 W/(m^2 K) (383, 423, 621, 843 and
  1,731 of 3,054); and a 485,376-tetrahedron stack that the direct solve refuses (603 of 4,415).
- T4 a residual above the limit after a "converged" iteration takes the fallback.
- T5 a zero right-hand side returns the prescribed temperature everywhere without iterating.
- T6 the cap is ceil(100 n^(1/3)) exactly, and SuperLU is asked for symmetric mode.
"""
import numpy as np
import pytest
import scipy.sparse.linalg as spla

import galerkin._spd_solve as spd
import galerkin.thermal3d as thermal3d
from galerkin.mesh3d import box_mesh
from galerkin.thermal3d import solve_steady_heat_3d

N_STAR = 10_000


def _problem(free):
    """A 22 x 22 x 21 box (11,638 nodes) of two conductivities with a source, the bottom face
    at 300 K and further exterior nodes at 310 K so that exactly ``free`` nodes stay free."""
    mesh = box_mesh(2e-3, 2e-3, 1e-3, 22, 22, 21)
    exterior = mesh.boundary_nodes()
    z = mesh.nodes[exterior, 2]
    bottom = exterior[z <= 1e-12]
    others = exterior[z > 1e-12]
    count = mesh.num_nodes - free - len(bottom)
    assert 0 <= count <= len(others)
    prescribed = {int(n): 300.0 for n in bottom}
    prescribed.update({int(n): 310.0 for n in others[len(others) - count:]})
    centroid_z = mesh.nodes[mesh.tets].mean(axis=1)[:, 2]
    kwargs = {"thermal_conductivity": 130.0, "prescribed_temperature": prescribed,
              "heat_source_density": np.where(centroid_z > 0.5e-3, 1e9, 0.0)}
    return mesh, kwargs, {"bottom": bottom, "others": others[len(others) - count:]}


def _spy(monkeypatch):
    calls = {"direct_small": 0, "cg": 0, "fallback": 0}
    small, cg, direct = thermal3d._solve_dirichlet, spd._iterate, spd._direct

    def count(name, function):
        def wrapped(*args, **kwargs):
            calls[name] += 1
            return function(*args, **kwargs)
        return wrapped
    monkeypatch.setattr(thermal3d, "_solve_dirichlet", count("direct_small", small))
    monkeypatch.setattr(spd, "_iterate", count("cg", cg))
    monkeypatch.setattr(spd, "_direct", count("fallback", direct))
    return calls


def _direct_reference(mesh, kwargs):
    """Today's solve of the same system: the threshold raised so that ``spsolve`` runs."""
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(spd, "ITERATIVE_ABOVE", mesh.num_nodes)
        return solve_steady_heat_3d(mesh, **kwargs)


def _gates(result, reference, groups):
    rise = float(reference.temperature.max() - reference.temperature.min())
    assert rise > 1.0
    assert np.max(np.abs(result.temperature - reference.temperature)) <= 1e-10 * rise                     # G1
    fixed = result.prescribed_node_ids
    free = np.setdiff1d(np.arange(len(result.temperature)), fixed)
    rates = (result.generated_heat_rate, result.reaction_heat_rate)
    throughput = sum(float(np.abs(rate).sum()) for rate in rates)
    assert np.max(np.abs(result.residual_heat_rate[free])) <= 1e-12 * throughput                          # G2, in W
    assert result.relative_conservation_residual <= 1e-12                                                 # G3
    for nodes in groups.values():                                                                         # G4
        assert abs(float(result.reaction_heat_rate[nodes].sum())
                   - float(reference.reaction_heat_rate[nodes].sum())) <= 1e-10 * throughput


def test_t1_ten_thousand_free_unknowns_keep_the_direct_solve_bit_for_bit(monkeypatch):
    mesh, kwargs, _ = _problem(N_STAR)
    assert mesh.num_nodes - len(kwargs["prescribed_temperature"]) == N_STAR == spd.ITERATIVE_ABOVE
    reference = _direct_reference(mesh, kwargs)
    calls = _spy(monkeypatch)
    result = solve_steady_heat_3d(mesh, **kwargs)
    assert calls == {"direct_small": 1, "cg": 0, "fallback": 0}
    assert result.temperature.tobytes() == reference.temperature.tobytes()
    assert result.reaction_heat_rate.tobytes() == reference.reaction_heat_rate.tobytes()


def test_t1_t2_one_more_unknown_takes_the_iterative_path_within_the_gates(monkeypatch):
    mesh, kwargs, groups = _problem(N_STAR + 1)
    reference = _direct_reference(mesh, kwargs)
    calls = _spy(monkeypatch)
    result = solve_steady_heat_3d(mesh, **kwargs)
    assert calls == {"direct_small": 0, "cg": 1, "fallback": 0}                                           # G5
    _gates(result, reference, groups)
    system_measure = _measure(mesh, kwargs, result)
    assert system_measure <= 1e-12                                                                        # G2, the solver's measure


def _measure(mesh, kwargs, result):
    """The solver's normalized free residual of ``result``, recomputed from an independent assembly."""
    from galerkin.assembly3d import assemble_stiffness_3d
    k = np.full(mesh.num_tets, kwargs["thermal_conductivity"])
    stiffness = assemble_stiffness_3d(mesh, k).tocsr()
    increment = result.temperature - 300.0
    load = result.generated_heat_rate
    free = np.setdiff1d(np.arange(mesh.num_nodes), result.prescribed_node_ids)
    return spd.residual_measure(stiffness, increment, load, free)


def test_t3_a_reached_cap_takes_the_fallback_and_passes_the_gates(monkeypatch):
    mesh, kwargs, groups = _problem(N_STAR + 1)
    reference = _direct_reference(mesh, kwargs)
    monkeypatch.setattr(spd, "iteration_cap", lambda n: 1)
    calls = _spy(monkeypatch)
    result = solve_steady_heat_3d(mesh, **kwargs)
    assert calls == {"direct_small": 0, "cg": 1, "fallback": 1}
    _gates(result, reference, groups)


def test_t4_a_residual_above_the_limit_takes_the_fallback(monkeypatch):
    mesh, kwargs, groups = _problem(N_STAR + 1)
    reference = _direct_reference(mesh, kwargs)
    converged = spd._iterate

    def perturbed(A, b):
        x, ok = converged(A, b)
        assert ok
        return x * (1.0 + 1e-9), True                  # "converged", residual measure about 1e-9
    monkeypatch.setattr(spd, "_iterate", perturbed)
    calls = {"fallback": 0}
    direct = spd._direct

    def counted(A, b):
        calls["fallback"] += 1
        return direct(A, b)
    monkeypatch.setattr(spd, "_direct", counted)
    result = solve_steady_heat_3d(mesh, **kwargs)
    assert calls["fallback"] == 1
    _gates(result, reference, groups)


def test_t5_a_zero_right_hand_side_is_the_prescribed_temperature_without_iterating(monkeypatch):
    mesh, kwargs, _ = _problem(N_STAR + 1)
    kwargs["prescribed_temperature"] = dict.fromkeys(kwargs["prescribed_temperature"], 300.0)
    kwargs["heat_source_density"] = None
    calls = _spy(monkeypatch)
    result = solve_steady_heat_3d(mesh, **kwargs)
    assert calls == {"direct_small": 0, "cg": 0, "fallback": 0}
    assert np.all(result.temperature == 300.0)
    assert np.all(result.reaction_heat_rate == 0.0) and result.relative_conservation_residual == 0.0


@pytest.mark.parametrize("n", [1, 2, 7, 8, 9, 999, 1000, 1001, 10_001, 109_084, 999_999, 1_000_000, 1_000_001,
                               2_097_151, 10 ** 9, 10 ** 12 + 1])
def test_t6_the_cap_is_the_ceiling_of_one_hundred_cube_roots(n):
    cap = spd.iteration_cap(n)
    assert cap ** 3 >= 10 ** 6 * n > (cap - 1) ** 3


def test_t6_the_cap_at_the_registered_sizes():
    assert spd.iteration_cap(10_001) == 2155
    assert spd.iteration_cap(109_084) == 4779
    assert (spd.ITERATIVE_ABOVE, spd.CG_RTOL, spd.RESIDUAL_LIMIT) == (10_000, 1e-13, 1e-12)


def test_t6_the_fallback_asks_superlu_for_symmetric_mode(monkeypatch):
    seen = {}
    splu = spla.splu

    def recorded(A, **options):
        seen.update(options)
        return splu(A, **options)
    monkeypatch.setattr(spd.spla, "splu", recorded)
    mesh = box_mesh(1.0, 1.0, 1.0, 3, 3, 3)
    from galerkin.assembly3d import assemble_stiffness_3d
    K = assemble_stiffness_3d(mesh, 1.0).tocsr()
    fixed = {int(n): 0.0 for n in mesh.boundary_nodes()}
    free = np.setdiff1d(np.arange(mesh.num_nodes), list(fixed))
    A = K[free][:, free]
    b = np.arange(1.0, len(free) + 1)
    x = spd._direct(A, b)
    assert seen == {"permc_spec": "MMD_AT_PLUS_A", "diag_pivot_thresh": 0.0, "options": {"SymmetricMode": True}}
    assert np.max(np.abs(A @ x - b)) <= 1e-12 * np.max(np.abs(b))


def test_a_diagonal_that_is_not_positive_goes_to_the_direct_solve(monkeypatch):
    import scipy.sparse as sp
    K = sp.csr_matrix(np.array([[2.0, -1.0, 0.0], [-1.0, 0.0, -1.0], [0.0, -1.0, 2.0]]))   # indefinite, regular
    called = {"cg": 0}
    monkeypatch.setattr(spd, "_iterate", lambda A, b: called.__setitem__("cg", 1))
    V = spd.solve_dirichlet_spd(K, np.array([1.0, 2.0, 3.0]), {})
    assert called["cg"] == 0
    assert np.allclose(K @ V, [1.0, 2.0, 3.0], rtol=0, atol=1e-12)
