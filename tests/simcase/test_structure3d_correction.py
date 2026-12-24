# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A first-order elastic solution whose force or work check fails is corrected once and checked again
(cad_document_v11.md section 10, as version 16 says): solved again with galerkin's correction against the residual
of the element stresses in twice the working precision (``correction=True``), every field taken from the corrected
solution, the same bound 1e-9. A run that still fails is refused as before.

The case (data/cad_cantilever_poisson049.json): a cantilever 50 x 10 x 1 mm, E 200 GPa, Poisson's ratio 0.49,
clamped at x = 0, 10 N along z on x = 50, first order. At h 0.5 mm the factored solution leaves a residual of about
1.3e-8 of the load (|K||u|/|f| about 5e7: rounding of one double-precision factorization), and its work check measured
1.348e-9, over the bound, on every OpenBLAS kernel measured; the corrected one gives about 1e-15. At h 0.4 mm it measured
1.930e-9 on one kernel and passed on the others. Needs the pinned CAD worker and
the compiled mesher; without them the tests are skipped, not passed.
"""
import json
import math
from pathlib import Path

import numpy as np
import pytest

import test_studio_cad_accepted_structure as T
import test_studio_cad_order2_limits as O
from simcase import structure3d
from simcase.studio import cad_study, cad_structure

native = T.native
DOC = json.loads((Path(__file__).parent / "data" / "cad_cantilever_poisson049.json").read_text(encoding="utf-8"))


def problem(h):
    checked = cad_study.check(DOC, "study7", h, None)
    assert "refusal" not in checked, checked
    meshed = cad_study.mesh_run(checked, O.Jobs())
    inputs = meshed["inputs"]
    mesh = cad_study.Mesh(meshed["volume"], inputs)
    el = cad_structure._Elastic(mesh, inputs["structure"])
    return mesh, el, {b: inputs["structure"]["bodies"][b]["E"] for b in mesh.bodies}


def ratios(mesh, el, young, solution):
    load_work, stress_work, force, force_scale, work_scale, _, _ = structure3d.work_terms(mesh.galerkin, solution,
                                                                                          young, el.nu)
    return float(np.abs(force).max() / force_scale), abs(load_work - stress_work) / work_scale


@pytest.mark.parametrize("h", [0.5, 0.4])
def test_a_solution_over_the_bound_is_corrected_once_and_passes(native, h):
    """At h 0.5 the uncorrected solution fails on every OpenBLAS kernel measured (Haswell, Zen, SkylakeX, Prescott);
    at h 0.4 it failed on one (1.93e-9) and passed on the others (9.3e-10 and 2.2e-10): its rounding depends on the
    kernel. Either way the returned solution passes, and it is the uncorrected one when that passed (not solved
    again) and the corrected one otherwise."""
    from galerkin.elasticity3d import solve_elasticity_3d
    mesh, el, young = problem(h)
    given = dict(youngs_modulus=young, poisson_ratio=el.nu, prescribed_displacement=el.prescribed, traction=el.traction)
    plain = solve_elasticity_3d(mesh.galerkin, **given)
    failed = ratios(mesh, el, young, plain)[1] > structure3d.BALANCE_BOUND
    if h == 0.5:
        assert failed                                                              # the case needs the correction
    solution, _ = structure3d.solve_linear_elastic3d(mesh.galerkin, el.prescribed, young, el.nu, traction=el.traction)
    force, work = ratios(mesh, el, young, solution)
    assert force <= structure3d.BALANCE_BOUND and work <= structure3d.BALANCE_BOUND
    expected = solve_elasticity_3d(mesh.galerkin, **given, correction=True) if failed else plain
    for name in ("displacement", "stress", "strain", "reaction_force"):            # every field from the one returned
        assert np.array_equal(np.asarray(getattr(solution, name)), np.asarray(getattr(expected, name))), name
    u0, u1 = np.asarray(plain.displacement), np.asarray(solution.displacement)
    assert np.abs(u1 - u0).max() <= 1e-6 * np.abs(u0).max()                       # the same answer, to rounding


def test_the_run_passes_and_the_record_carries_the_corrected_solution(native):
    reply = cad_study.run(DOC, "study7", 0.5, None, jobs=O.Jobs())
    assert reply.get("ok"), {k: reply.get(k) for k in ("code", "params", "refused")}
    v = reply["record"]["values"]
    scale = math.fsum(abs(x) for r in v["reactions_n"].values() for x in r) + 10.0
    assert max(abs(x) for x in v["force_balance_n"]) <= 1e-9 * scale
    assert abs(v["stress_work_j"] - v["load_work_j"]) <= 1e-9 * abs(v["load_work_j"])
    assert "solver" not in reply["record"]                                          # order 1 adds no key


def test_a_solution_that_passes_is_not_solved_again(native, monkeypatch):
    """A model the first solve settles keeps its bits: the bimetal cantilever passes as before."""
    import galerkin.elasticity3d as E
    calls = []
    real = E.solve_elasticity_3d
    monkeypatch.setattr(E, "solve_elasticity_3d", lambda *a, **k: calls.append(k.get("correction")) or real(*a, **k))
    doc = O.bimetal_cantilever(2.0, element_order=1)
    checked = cad_study.check(doc, "study99", 2.0, None)
    meshed = cad_study.mesh_run(checked, O.Jobs())
    inputs = meshed["inputs"]
    mesh = cad_study.Mesh(meshed["volume"], inputs)
    el = cad_structure._Elastic(mesh, inputs["structure"])
    young = {b: inputs["structure"]["bodies"][b]["E"] for b in mesh.bodies}
    structure3d.solve_linear_elastic3d(mesh.galerkin, el.prescribed, young, el.nu, traction=el.traction)
    assert calls == [None]


# ---- without the CAD path: thin plates (the curved session's cases) ------------------------------------------------
# A steel plate 50 x 10 x 1 mm clamped at x = 0, Poisson's ratio 0.3: under its own weight alone at h 0.5 mm the
# uncorrected work check measured 3.09e-9, and heated by 100 K through its thickness at h 0.25 mm 1.27e-9 (the curved
# session's numbers, one kernel). Whether a given kernel's rounding fails is not asserted where it varies; what is
# asserted is that the returned solution passes and is the corrected one exactly when the first failed.

def plate(cells_x, cells_y, cells_z):
    from galerkin import box_mesh
    mesh = box_mesh(.05, .01, .001, cells_x, cells_y, cells_z)
    held = {(int(n), c): 0.0 for n in np.flatnonzero(mesh.nodes[:, 0] <= 1e-12) for c in range(3)}
    return mesh, held


def first_fails(mesh, solution, young, nu, **thermal):
    return ratios_of(mesh, solution, young, nu, **thermal) > structure3d.BALANCE_BOUND


def ratios_of(mesh, solution, young, nu, **thermal):
    load_work, stress_work, force, force_scale, work_scale, _, _ = structure3d.work_terms(
        mesh, solution, young, nu, thermal.get("temperature"), thermal.get("stress_free_temperature"),
        thermal.get("linear_expansion_coefficient"))
    return max(float(np.abs(force).max() / force_scale), abs(load_work - stress_work) / work_scale)


def test_a_plate_under_its_own_weight_is_corrected_where_its_first_solution_fails():
    from galerkin.elasticity3d import solve_elasticity_3d
    mesh, held = plate(100, 20, 2)
    weight = np.array([0.0, 0.0, -7800.0 * 9.80665])
    given = dict(youngs_modulus=2e11, poisson_ratio=0.3, prescribed_displacement=held, body_force_density=weight)
    plain = solve_elasticity_3d(mesh, **given)
    solution, _ = structure3d.solve_linear_elastic3d(mesh, held, 2e11, 0.3, body_force_density=weight)
    assert ratios_of(mesh, solution, 2e11, 0.3) <= structure3d.BALANCE_BOUND
    expected = solve_elasticity_3d(mesh, **given, correction=True) if first_fails(mesh, plain, 2e11, 0.3) else plain
    assert np.array_equal(np.asarray(solution.displacement), np.asarray(expected.displacement))


def test_a_heated_plate_through_linear_elastic3d_keeps_one_operator_and_corrects_every_later_solve():
    """100 K through the thickness at h 0.25 mm (123,615 free unknowns). LinearElastic3D drops its first operator
    before it builds the corrected one, and solves every later temperature with the corrected one."""
    from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
    mesh, held = plate(200, 40, 4)
    T = 300.0 + 100.0 * mesh.nodes[:, 2] / 0.001
    heat = dict(temperature=T, stress_free_temperature=300.0, linear_expansion_coefficient=1.2e-5)
    given = dict(youngs_modulus=2e11, poisson_ratio=0.3, prescribed_displacement=held)
    plain = solve_thermoelasticity_3d(mesh, **given, **heat)
    failed = first_fails(mesh, plain, 2e11, 0.3, **heat)
    operator = structure3d.LinearElastic3D(mesh, held, 2e11, 0.3)
    one, _ = operator.solve(T, 300.0, 1.2e-5)
    assert ratios_of(mesh, one, 2e11, 0.3, **heat) <= structure3d.BALANCE_BOUND
    corrected = solve_thermoelasticity_3d(mesh, **given, **heat, correction=True)
    assert np.array_equal(np.asarray(one.displacement), np.asarray((corrected if failed else plain).displacement))
    assert operator._corrected is failed
    two, _ = operator.solve(T, 300.0, 1.2e-5)                       # a later solve: the operator it now holds
    assert np.array_equal(np.asarray(two.displacement), np.asarray(one.displacement))


def test_a_corrected_solution_that_still_fails_is_refused_for_its_balance(monkeypatch):
    mesh, held = plate(40, 8, 2)
    weight = np.array([0.0, 0.0, -7800.0 * 9.80665])
    monkeypatch.setattr(structure3d, "BALANCE_BOUND", 1e-300)       # both checks fail
    with pytest.raises(ValueError) as refused:
        structure3d.solve_linear_elastic3d(mesh, held, 2e11, 0.3, body_force_density=weight)
    assert getattr(refused.value, "balance_error", None) is not None
    operator = structure3d.LinearElastic3D(mesh, held, 2e11, 0.3)
    with pytest.raises(ValueError) as refused:
        operator.solve(np.full(mesh.num_nodes, 310.0), 300.0, 1.2e-5)
    assert getattr(refused.value, "balance_error", None) is not None and operator._corrected


def test_an_error_of_galerkin_inside_the_corrected_solve_gives_the_first_refusal(monkeypatch):
    import galerkin.elasticity3d as E
    mesh, held = plate(40, 8, 2)
    weight = np.array([0.0, 0.0, -7800.0 * 9.80665])
    monkeypatch.setattr(structure3d, "BALANCE_BOUND", 1e-300)
    real = E.solve_elasticity_3d

    def failing(*args, correction=False, **kwargs):
        if correction:
            raise ValueError("bonded elasticity failed the normalized free equilibrium check")
        return real(*args, **kwargs)
    monkeypatch.setattr(E, "solve_elasticity_3d", failing)
    with pytest.raises(ValueError) as refused:
        structure3d.solve_linear_elastic3d(mesh, held, 2e11, 0.3, body_force_density=weight)
    assert getattr(refused.value, "balance_error", None) is not None
