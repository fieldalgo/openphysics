# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The public linear-solve fields of the 3D flow results: Stokes3DResult.linear_iterations and
linear_relative_residual, NavierStokes3DResult.linear_iterations and TransientNavierStokes3DResult.linear_iterations.

- The direct solves report None, and their other fields are bit-identical to the results without the fields (the
  same arrays, compared byte for byte against a second call, and the dataclass's other fields in order).
- The iterative solves report what the solver did: the MINRES count and true relative residual of the internal
  record (_stokes3d_iterative.LAST), and the GMRES count of every linear solve in order, the same as the test hook
  LAST of each Navier-Stokes engine (the steady start first).
"""
import dataclasses

import numpy as np
import pytest

import test_navier_stokes3d as t
import test_stokes3d as cases
from galerkin import _stokes3d_iterative as iterative
from galerkin import navier_stokes3d as ns3d
from galerkin import transient_navier_stokes3d as tns
from galerkin.mesh3d import box_mesh
from galerkin.navier_stokes3d import solve_navier_stokes_3d
from galerkin.stokes3d import solve_stokes_3d
from galerkin.transient_navier_stokes3d import solve_transient_navier_stokes_3d

NEW = {"linear_iterations", "linear_relative_residual"}


def _stokes():
    return cases.duct_mesh(4, 0.75), dict(dynamic_viscosity=1.0, prescribed_velocity=cases.DUCT_WALLS,
                                          traction=cases.duct_traction(0.75))


def _channel(n=2, steps=2):
    def traction(sign):
        def f(x, _t):
            p = 2.0 - x[:, 0]
            return sign*np.column_stack([-p, (1 - 2*x[:, 1])/2, 0*p])
        return f
    walls = {"y0": (0.0, 0.0, 0.0), "y1": (0.0, 0.0, 0.0), "z0": (None, None, 0.0), "z1": (None, None, 0.0)}
    return box_mesh(2.0, 1.0, 0.5, 2*n, n, max(1, n//2)), dict(
        mass_density=1.0, dynamic_viscosity=0.1, time=np.linspace(0.0, 0.05*steps, steps + 1),
        initial_velocity=lambda x: np.zeros((len(x), 3)), prescribed_velocity=walls,
        traction={"x0": traction(-1.0), "x1": traction(+1.0)})


def _same(a, b):
    """Every field but the new ones, arrays byte for byte."""
    for field in dataclasses.fields(a):
        if field.name in NEW:
            continue
        x, y = getattr(a, field.name), getattr(b, field.name)
        if isinstance(x, np.ndarray):
            assert x.tobytes() == y.tobytes(), field.name
        elif hasattr(x, "items"):
            assert sorted(x) == sorted(y), field.name
            for k in x:
                assert np.asarray(x[k]).tobytes() == np.asarray(y[k]).tobytes(), (field.name, k)
        elif field.name != "mesh":
            assert x == y, field.name


def test_direct_solves_report_none_and_keep_their_fields():
    mesh, kwargs = _stokes()
    a, b = solve_stokes_3d(mesh, **kwargs), solve_stokes_3d(mesh, **kwargs)
    assert (a.linear_iterations, a.linear_relative_residual) == (None, None)
    _same(a, b)
    ns = t.solve_b(3, 10.0)[0]
    assert ns.linear_iterations is None
    mesh, kwargs = _channel()
    tr = solve_transient_navier_stokes_3d(mesh, **kwargs)
    assert tr.linear_iterations is None
    assert [f.name for f in dataclasses.fields(tr)][-1] == "linear_iterations"


def test_minres_reports_its_count_and_true_residual():
    pytest.importorskip("pyamg")
    mesh, kwargs = _stokes()
    for solver in ("minres", "minres-amg"):
        r = solve_stokes_3d(mesh, solver=solver, relative_tolerance=1e-10, **kwargs)
        assert r.linear_iterations == iterative.LAST["iterations"] and r.linear_iterations > 0
        assert r.linear_relative_residual == pytest.approx(iterative.LAST["residual"], rel=0, abs=0)
        assert r.linear_relative_residual <= 1e-9
        assert r.UNITS["linear_iterations"] == "1"


def test_gmres_reports_every_linear_solve_in_order():
    pytest.importorskip("pyamg")
    r = t.solve_b(3, 10.0, solver="gmres")[0]
    start = ns3d.LAST["gmres_start_iterations"]
    expected = ([start] if start is not None else []) + list(ns3d.LAST["gmres_iterations"])
    assert r.linear_iterations == tuple(expected) and all(k > 0 for k in r.linear_iterations)
    assert len(r.linear_iterations) == r.iteration_count + (start is not None)
    mesh, kwargs = _channel()
    tr = solve_transient_navier_stokes_3d(mesh, solver="gmres", **kwargs)
    assert tr.linear_iterations == tuple(tns.LAST["gmres_iterations"])
    assert len(tr.linear_iterations) == tr.iteration_count
