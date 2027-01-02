# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""MINRES for 3D Stokes flow across a viscosity contrast: no restart before the tolerance, and no result that only the recurrence believes.

An inclusion in a duct, more or less viscous than the rest, against the direct solve. Until 2027-01-02 SciPy's minres was restarted here
hundreds of times and stopped at 5,000 iterations from a contrast of 1e4.
"""
import numpy as np
import pytest

import test_stokes3d as cases
from galerkin import _stokes3d_iterative as iterative
from galerkin.mesh3d import Mesh3D
from galerkin.stokes3d import solve_stokes_3d


def duct(viscosity):
    """A duct on 6 x 6 x 6 split cells with an off-centre inclusion ``in`` in the fluid ``out``."""
    plain = cases.duct_mesh(6, 0.6)
    nodes, tets = plain.nodes, plain.tets
    place = (nodes[tets].mean(axis=1) - nodes.min(axis=0))/np.ptp(nodes, axis=0)
    inside = np.all((place > (0.34, 0.34, 0.5)) & (place < (0.66, 0.66, 0.84)), axis=1)
    assert 50 < inside.sum() < 400
    mesh = Mesh3D(nodes, tets, regions=inside.astype(int), region_names=["out", "in"], tagged_faces=plain.tagged_faces)
    return mesh, dict(dynamic_viscosity=viscosity, prescribed_velocity=cases.DUCT_WALLS, traction=cases.duct_traction(0.6))


def relative(a, b):
    return float(np.max(np.abs(a - b))/np.max(np.abs(b)))


@pytest.mark.parametrize("solver", ["minres", "minres-amg"])
@pytest.mark.parametrize("ratio", [2.0, 1e4, 1e-4, 1e6])
def test_an_inclusion_matches_the_direct_solve_without_hundreds_of_restarts(ratio, solver):
    if solver == "minres-amg":
        pytest.importorskip("pyamg")
    mesh, kwargs = duct({"out": 1.0, "in": ratio})
    direct = solve_stokes_3d(mesh, **kwargs)
    result = solve_stokes_3d(mesh, solver=solver, **kwargs)
    assert relative(result.velocity, direct.velocity) <= 1e-6 and relative(result.pressure, direct.pressure) <= 1e-6
    assert len(iterative.LAST["calls"]) <= 3 and iterative.LAST["iterations"] <= 1500
    assert result.linear_relative_residual <= 1e-9


def test_regions_of_one_viscosity_keep_the_earlier_iteration(monkeypatch):
    mesh, kwargs = duct(3.0)
    plain = solve_stokes_3d(mesh, solver="minres", **kwargs)
    monkeypatch.setattr(iterative, "_KrylovRun", None)                   # not read
    named = solve_stokes_3d(mesh, solver="minres", **{**kwargs, "dynamic_viscosity": {"out": 3.0, "in": 3.0}})
    assert np.array_equal(plain.velocity, named.velocity) and np.array_equal(plain.pressure, named.pressure)


def test_a_recurrence_that_drifts_from_its_residual_is_caught(monkeypatch):
    """The iterate is disturbed once after step 50; the recurred norm does not know of it."""
    mesh, kwargs = duct({"out": 1.0, "in": 100.0})
    direct, step, done = solve_stokes_3d(mesh, **kwargs), iterative._KrylovRun.step, []

    def disturbed(self):
        going = step(self)
        done.append(1)
        if len(done) == 50:
            self.x = self.x + 1e-4*np.max(np.abs(self.x))*np.cos(np.arange(len(self.x)))
        return going
    monkeypatch.setattr(iterative._KrylovRun, "step", disturbed)
    result = solve_stokes_3d(mesh, solver="minres", **kwargs)
    assert len(iterative.LAST["calls"]) > 1                              # it started again from the disturbed iterate
    assert relative(result.velocity, direct.velocity) <= 1e-6


def test_the_limit_refuses_and_returns_nothing(monkeypatch):
    mesh, kwargs = duct({"out": 1.0, "in": 1e4})
    monkeypatch.setattr(iterative, "MAX_ITERATIONS", 40)
    with pytest.raises(ValueError, match="MINRES stopped after 40 iterations"):
        solve_stokes_3d(mesh, solver="minres", **kwargs)


def test_a_residual_that_hides_the_thin_fluid_is_not_accepted(monkeypatch):
    """With the plain residual small and the weighted one not, the words say what may be wrong."""
    mesh, kwargs = duct({"out": 1.0, "in": 1e4})
    monkeypatch.setattr(iterative, "_uninterrupted", lambda system, rhs, *a: (np.zeros_like(rhs), [7], 1e-12, 1))
    with pytest.raises(ValueError, match="MINRES stopped after 7 iterations: the residual weighted by the viscosities"):
        solve_stokes_3d(mesh, solver="minres", **kwargs)
