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
