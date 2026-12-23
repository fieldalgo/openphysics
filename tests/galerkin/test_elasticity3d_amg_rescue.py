# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``preconditioner="diagonal_then_amg"`` of the static 3D elastic solves: the diagonal iteration first, AMG only where
that does not converge, the factorization after both.

- what the diagonal solves has the same bits as without the option, one operator's later solves included;
- a nearly incompressible cube (Poisson ratio 0.499, 13,872 unknowns), whose diagonal iteration ends at its limit, is
  accepted with AMG, within 1e-10 of the factorization, and nothing is factored;
- a refused correction is not a reason for AMG, and where AMG does not converge either the factorization solves, to the bit.
"""
import numpy as np
import pytest

pytest.importorskip("pyamg")

import elasticity3d_amg_cases as cases  # noqa: E402
import galerkin._spd_solve as spd  # noqa: E402
from galerkin.elasticity3d import solve_elasticity_3d  # noqa: E402
from galerkin.mesh3d import box_mesh  # noqa: E402
from galerkin.thermoelasticity3d import ThermoelasticOperator3D, solve_thermoelasticity_3d  # noqa: E402

RESCUE = {"preconditioner": "diagonal_then_amg"}
FIELDS = ("displacement", "strain", "stress", "applied_force", "reaction_force", "residual_force")


def same_bytes(a, b):
    for name in FIELDS:
        assert np.asarray(getattr(a, name)).tobytes() == np.asarray(getattr(b, name)).tobytes(), name


def soft(poisson_ratio=0.499):
    """The 10 mm cube held on a face, 16 cells a side, of ``poisson_ratio``."""
    mesh, keywords, _ = cases.weak(16)
    return mesh, dict(keywords, poisson_ratio=poisson_ratio)


def thermal(mesh, keywords, rise):
    return dict(temperature=300.0 + rise * mesh.nodes[:, 2] / 0.01, stress_free_temperature=300.0,
                linear_expansion_coefficient=1.2e-5), {k: v for k, v in keywords.items() if k != "body_force_density"}


def test_what_the_diagonal_solves_keeps_its_bits():
    mesh, keywords = soft(0.3)
    plain, rescued = solve_elasticity_3d(mesh, **keywords), solve_elasticity_3d(mesh, **keywords, **RESCUE)
    same_bytes(plain, rescued)
    assert dict(plain.solver_path) == dict(rescued.solver_path)
    assert rescued.solver_path["preconditioner"] == "diagonal" and not rescued.solver_path["factorized"]


def test_amg_solves_what_the_diagonal_does_not_and_nothing_is_factored(monkeypatch):
    mesh, keywords = soft()
    factored = solve_elasticity_3d(mesh, **keywords)
    limit = spd.first_solve_limit(spd.iteration_cap(13_872))
    assert dict(factored.solver_path) == dict(preconditioner="diagonal", iterations=limit, factorized=True)
    rescued = solve_elasticity_3d(mesh, **keywords, **RESCUE)
    path = rescued.solver_path
    assert path["preconditioner"] == "amg" and not path["factorized"] and limit < path["iterations"] < limit + 600
    for name in ("displacement", "stress"):
        a, b = np.asarray(getattr(rescued, name)), np.asarray(getattr(factored, name))
        assert np.abs(a - b).max() <= 1e-10 * np.abs(b).max(), name


def test_an_operator_solves_each_temperature_as_a_new_solve_would():
    mesh, keywords = soft()
    operator = ThermoelasticOperator3D(mesh, **thermal(mesh, keywords, 0.0)[1], **RESCUE)
    for rise in (50.0, 80.0):
        heat, rest = thermal(mesh, keywords, rise)
        kept = operator.solve(**heat)
        same_bytes(kept, solve_thermoelasticity_3d(mesh, **heat, **rest, **RESCUE))
        assert kept.solver_path["preconditioner"] == "amg" and not kept.solver_path["factorized"]


def test_where_amg_does_not_converge_either_the_factorization_solves(monkeypatch):
    mesh, keywords = soft()
    plain = solve_elasticity_3d(mesh, **keywords)
    monkeypatch.setattr(spd, "AMG_ITERATION_CAP", 10)
    rescued = solve_elasticity_3d(mesh, **keywords, **RESCUE)
    same_bytes(plain, rescued)
    assert rescued.solver_path["factorized"]


def test_a_refused_correction_goes_to_the_factorization_as_before(monkeypatch):
    import galerkin._elasticity3d as e3
    mesh, keywords = soft(0.3)
    monkeypatch.setattr(e3, "CORRECTION_LIMIT", 0.0)
    monkeypatch.setattr(spd, "ACCURATE_ROUNDS", 0, raising=False)     # else, with them, six corrections use the cap up, which is not converging
    plain, rescued = solve_elasticity_3d(mesh, **keywords), solve_elasticity_3d(mesh, **keywords, **RESCUE)
    same_bytes(plain, rescued)
    assert dict(plain.solver_path) == dict(rescued.solver_path) and plain.solver_path["factorized"]


def test_without_a_factorization_amg_follows_the_whole_cap():
    mesh, keywords = soft()
    rescued = solve_elasticity_3d(mesh, **keywords, **RESCUE, direct_fallback=False)
    assert rescued.solver_path["preconditioner"] in ("diagonal", "amg") and not rescued.solver_path["factorized"]


def test_a_small_system_is_factored_with_the_same_bits():
    mesh = box_mesh(0.01, 0.01, 0.01, 6, 6, 6)
    face = np.flatnonzero(mesh.nodes[:, 2] <= 1e-12)
    keywords = dict(cases.STEEL, prescribed_displacement={(int(i), c): 0.0 for i in face for c in range(3)},
                    traction={"z1": (1e6, 0.0, 0.0)})
    same_bytes(solve_elasticity_3d(mesh, **keywords), solve_elasticity_3d(mesh, **keywords, **RESCUE))
