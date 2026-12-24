# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""S7 of the 3D reacting-species verification (amendment 1 item 10): the iterative path against the direct one.

The case: unit cube, one species A, u = (1, 0, 0) m/s, D = 2.5e-3 m^2/s, a first-order reaction k = 10 1/s (S6a's
first problem on the cube: Da 10, Pe 400), inlet x0 by MassTransfer(u, 1), the other faces natural, SUPG. S7a
(default run): box_mesh n = 16 (4,913 unknowns), "direct" against "gmres": concentrations equal to 1e-8 relative,
Newton iterations within +-1, the closure as S4 (Newton's tolerance 1e-12, set by the test), and "auto" takes the
path that MAX_DIRECT_UNKNOWNS names (set below and at the case's size). S7b (slow): n = 38 (59,319 unknowns), the same
gates but "auto". S7c (about 1,000,000 unknowns by GMRES, peak RSS <= 8 GB) is a study:
studies/species_transport3d_long_cases.py s7c.
"""
import numpy as np
import pytest

from galerkin import species_transport as st
from galerkin import species_transport3d as st3
from galerkin.mesh3d import box_mesh
from species_transport3d_cases import closure_share, first_order


def s7_run(n, linear_solver):
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    return st3.solve_species_transport_3d(
        mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=2.5e-3)], reactions=[first_order(k=10.0)],
        advection_velocity=(1.0, 0.0, 0.0), stabilization="supg", linear_solver=linear_solver,
        mass_transfer={"x0": {"A": st.MassTransfer(mass_transfer_coefficient=1.0, bulk_concentration=1.0)}})


def _compare(n, monkeypatch, record_property, iterative="gmres"):
    direct, krylov = s7_run(n, "direct"), s7_run(n, iterative)
    a, b = krylov.concentration["A"], direct.concentration["A"]
    difference = float(np.abs(a - b).max() / np.abs(b).max())
    with monkeypatch.context() as m:
        m.setattr(st3, "NEWTON_TOLERANCE", 1e-12)
        closures = {s: closure_share(s7_run(n, s).balance["A"]) for s in ("direct", iterative)}
    record_property("difference", difference)
    record_property("iterations", [direct.iteration_count, krylov.iteration_count])
    record_property("closures", closures)
    print(f"\nS7 n = {n}: difference {difference:.2e}, Newton iterations direct {direct.iteration_count}, gmres "
          f"{krylov.iteration_count}; closures {closures}")
    assert direct.linear_solver == "direct" and krylov.linear_solver == "gmres"
    assert difference <= 1e-8, difference
    assert abs(direct.iteration_count - krylov.iteration_count) <= 1
    assert max(closures.values()) <= 1e-10, closures


def test_s7a_gmres_equals_direct(monkeypatch, record_property):
    _compare(16, monkeypatch, record_property)
    unknowns = 17 ** 3
    for limit, path in ((unknowns - 1, "gmres"), (unknowns, "direct")):
        monkeypatch.setattr(st3, "MAX_DIRECT_UNKNOWNS", limit)
        assert s7_run(16, "auto").linear_solver == path


@pytest.mark.slow
def test_s7b_gmres_equals_direct_at_sixty_thousand_unknowns(monkeypatch, record_property):
    assert 39 ** 3 > st3.MAX_DIRECT_UNKNOWNS                             # "auto" takes GMRES (checked in _compare)
    _compare(38, monkeypatch, record_property, iterative="auto")


# ---- review, 2026-12-23: failed linear solves are the engine's error, with their own message ----------------------

def _problem(linear_solver):
    mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    return st3._Problem(mesh, [st.DilutedSpecies(name="A", diffusion_coefficient=1.0)], [], None, None,
                        {"x0": {"A": 1.0}}, None, None, None, None, "none", True, linear_solver)


@pytest.mark.parametrize("linear_solver", ["direct", "gmres"])
def test_a_singular_matrix_is_named_as_a_failed_factorization(linear_solver):
    import scipy.sparse as sp
    singular = sp.csc_matrix(np.ones((4, 4)))
    with pytest.raises(st3.core.LinearSolveError, match="singular to working precision"):
        _problem(linear_solver).factor(singular)


def test_a_non_finite_right_hand_side_is_named_by_gmres():
    import scipy.sparse as sp
    solver = _problem("gmres").factor(sp.csc_matrix(np.eye(3) * 2.0))
    with pytest.raises(st3.core.LinearSolveError, match="right-hand side is not finite"):
        solver.solve(np.array([1.0, np.nan, 0.0]))


@pytest.mark.parametrize("linear_solver", ["direct", "gmres"])
def test_a_failed_factorization_in_a_step_is_a_convergence_error_naming_it(linear_solver, monkeypatch):
    """Each factorization fails: the first TR stage reports it under its own name and the engine's error type; a
    fixed-step run does not retry."""
    def failing(*args, **kwargs):
        raise RuntimeError("Factor is exactly singular")
    monkeypatch.setattr(st3, "splu" if linear_solver == "direct" else "spilu", failing)
    with pytest.raises(st.SpeciesTransportConvergenceError, match="TR stage at t = 0 s: the .* failed: the matrix is "
                                                                   "singular"):
        st3.solve_species_transport_3d(box_mesh(1.0, 1.0, 1.0, 2, 2, 2),
                                       species=[st.DilutedSpecies(name="A", diffusion_coefficient=1.0)],
                                       reactions=[first_order(k=1.0)], prescribed_concentration={"x0": {"A": 1.0}},
                                       initial_concentration={"A": 0.0}, time=[0.0, 0.1], time_stepping="fixed",
                                       linear_solver=linear_solver)


def test_a_failed_factorization_of_the_step_estimate_is_a_convergence_error(monkeypatch):
    """SuperLU fails in the estimate's factorization only (M + beta J at the step's end): before, its RuntimeError
    escaped the step unconverted. A second-order rate, so that the estimate's matrix is not the last one factored."""
    from galerkin import _species_core as core
    original = st3.splu
    calls = {"estimate": False}

    def factor(*args, **kwargs):
        if calls["estimate"]:
            raise RuntimeError("Factor is exactly singular")
        return original(*args, **kwargs)
    original_step = core.tr_bdf2_step

    def step(problem, c_n, t, h, *ends, **more):            # ends: the core's one-sided data times, None here
        # fail only after both Newton stages, i.e. in the estimate: flag it when the second stage's Newton returns
        original_newton = core.newton

        def newton(p, stage, c0, what, **given):
            out = original_newton(p, stage, c0, what, **given)
            if what.startswith("BDF2"):
                calls["estimate"] = True
            return out
        monkeypatch.setattr(core, "newton", newton)
        try:
            return original_step(problem, c_n, t, h, *ends, **more)
        finally:
            monkeypatch.setattr(core, "newton", original_newton)
    monkeypatch.setattr(st3, "splu", factor)
    monkeypatch.setattr(core, "tr_bdf2_step", step)
    with pytest.raises(st.SpeciesTransportConvergenceError, match="the error estimate of the step from t = 0 s"):
        st3.solve_species_transport_3d(box_mesh(1.0, 1.0, 1.0, 2, 2, 2),
                                       species=[st.DilutedSpecies(name="A", diffusion_coefficient=1.0)],
                                       reactions=[st.MassActionReaction(stoichiometry={"A": -2},
                                                                        forward_rate_constant=1.0)],
                                       prescribed_concentration={"x0": {"A": 1.0}},
                                       initial_concentration={"A": 0.5}, time=[0.0, 0.1], time_stepping="fixed")


# ---- review, 2026-12-23: a solve whose memory estimate is above the limit is refused before assembly --------------

def test_a_solve_above_the_memory_estimate_limit_is_refused(monkeypatch):
    """S7c ran out of memory at 13.3 GB. The estimate (about 3.0 kB per tetrahedron for one species) is checked
    against MAX_ESTIMATED_MEMORY (8 GB) before any assembly; here with the limit lowered so that the case stays small."""
    mesh = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)                              # 384 tetrahedra: about 1.2 MB
    kwargs = dict(species=[st.DilutedSpecies(name="A", diffusion_coefficient=1.0)], reactions=[first_order(k=1.0)],
                  prescribed_concentration={"x0": {"A": 1.0}})
    st3.solve_species_transport_3d(mesh, **kwargs)
    assert st3.estimated_memory(6 * 99 ** 3, 1) > st3.MAX_ESTIMATED_MEMORY > st3.estimated_memory(6 * 49 ** 3, 1)
    monkeypatch.setattr(st3, "MAX_ESTIMATED_MEMORY", 1e6)
    with pytest.raises(ValueError, match="would need about 0.0 GB \\(384 tetrahedra, 1 species\\), above "
                                         "MAX_ESTIMATED_MEMORY"):
        st3.solve_species_transport_3d(mesh, **kwargs)
