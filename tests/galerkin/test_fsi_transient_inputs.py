# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fsi.solve_transient_fsi_2d: refusals and determinism (checks registered 2026-12-22, stage 3).

- N: input refusals naming the argument, among them an incompressible fluid enclosed by prescribed velocities and the
  deforming solid (no solution for a moving interface: refused by name, not hidden by the pressure gauge); two runs of
  5 steps on the plate cavity of fsi_transient_cases are bit-identical, and IQN-ILS and Aitken reach the same state to
  the coupling tolerance.
"""
import hashlib

import numpy as np
import pytest

import fsi_transient_cases as c
from galerkin.fsi import FsiConvergenceError, solve_transient_fsi_2d

WALL = {"left": (0.0, 0.0), "bottom": (0.0, 0.0), "top": (0.0, 0.0)}


@pytest.fixture(scope="module")
def cavity():
    mesh = c.plate_cavity()
    _solid, u0, _q = c.plate_start(mesh)
    return mesh, u0


def _base(cavity, **change):
    mesh, u0 = cavity
    kw = dict(mass_density=c.RHO_F, dynamic_viscosity=c.MU_F, prescribed_velocity=WALL, youngs_modulus=c.E_S,
              poisson_ratio=c.NU_S, solid_mass_density=c.RHO_S, prescribed_displacement={"clamp": (0.0, 0.0)},
              time=np.arange(6) * 0.01, initial_displacement=u0)
    kw.update(change)
    return mesh, kw


def test_n_an_enclosed_fluid_is_refused(cavity):
    mesh, kw = _base(cavity, prescribed_velocity=dict(WALL, open=(0.0, 0.0)))
    with pytest.raises(ValueError, match="is enclosed"):
        solve_transient_fsi_2d(mesh, **kw)


@pytest.mark.parametrize("change, error, words", [
    ({"coupling": "newton"}, ValueError, 'coupling must be "iqn-ils" or "aitken"'),
    ({"iteration_limit": 0}, ValueError, "iteration_limit must be an integer >= 1"),
    ({"reuse_steps": -1}, ValueError, "reuse_steps must be an integer >= 0"),
    ({"relative_tolerance": 0.0}, ValueError, "relative_tolerance must be finite and > 0"),
    ({"solid_mass_density": -1.0}, ValueError, "solid_mass_density must be finite and > 0"),
    ({"time": np.array([0.0, 0.01, 0.03])}, ValueError, "uniformly spaced"),
    ({"mesh_stiffness": "soft"}, ValueError, 'mesh_stiffness must be "area" or "uniform"'),
    ({"prescribed_velocity": "walls"}, TypeError, "prescribed_velocity"),
    ({"iteration_limit": "50"}, TypeError, "iteration_limit"),
    ({"initial_velocity": np.zeros((3, 2))}, ValueError, "initial_velocity must be a finite"),
])
def test_n_refusals(cavity, change, error, words):
    mesh, kw = _base(cavity, **change)
    with pytest.raises(error) as err:
        solve_transient_fsi_2d(mesh, **kw)
    assert words in str(err.value)


def test_n_a_too_small_iteration_limit_names_the_step(cavity):
    mesh, kw = _base(cavity, iteration_limit=1, relative_tolerance=1e-12)
    with pytest.raises(FsiConvergenceError, match="time step 1"):
        solve_transient_fsi_2d(mesh, **kw)


def _digest(r):
    arrays = [r.flow.velocity, r.flow.pressure, r.flow.node_coordinates, r.solid.displacement, r.solid.velocity]
    return hashlib.sha256(b"".join(np.ascontiguousarray(a).tobytes() for a in arrays)).hexdigest()


def test_n_runs_are_bit_identical_and_the_couplings_agree(cavity):
    mesh, kw = _base(cavity)
    first, second = solve_transient_fsi_2d(mesh, **kw), solve_transient_fsi_2d(mesh, **kw)
    assert _digest(first) == _digest(second)
    aitken = solve_transient_fsi_2d(mesh, **dict(kw, coupling="aitken"))
    tip = lambda r: r.solid.evaluate([(0.4, 0.5)])[-1, 0]                     # noqa: E731
    assert np.allclose(tip(aitken), tip(first), rtol=1e-5, atol=1e-9)
    assert len(first.coupling_iterations) == 5 and max(first.coupling_iterations) <= 100
