# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.steady_joule_heat3d: steady 3D Joule heating with sigma(T) by relaxed Picard iteration.

Behaviour only (the accuracy gates against the Kohlrausch relation run through simcase,
``tests/simcase/test_joule_steady3d_temperature.py``): a constant conductivity takes one pass equal to the two
direct solves; the stopping test; the failures raise ``JouleConvergenceError`` with the records and state of
the contract table; the input checks.
"""

import numpy as np
import pytest

from galerkin.electric3d import solve_steady_electric_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.steady_joule_heat3d import solve_steady_temperature_joule_heat_3d
from galerkin.temperature_joule_heating import ConductivityModel, JouleConvergenceError
from galerkin.thermal3d import solve_steady_heat_3d

K, S0, A, T0, L, W = 400.0, 5.8e7, 0.004, 300.0, 10e-3, 1e-3
V = 0.05


def model(lo=250.0, hi=450.0):
    return ConductivityModel(lambda t: S0 / (1 + A * (t - T0)), (lo, hi))


def bar(n=8):
    mesh = box_mesh(W, W, L, 1, 1, n)
    ends = np.flatnonzero((mesh.nodes[:, 2] == 0) | (mesh.nodes[:, 2] == L))
    return mesh, {int(i): T0 for i in ends}


def solve(mesh, fixed, sigma, **kw):
    args = dict(electrical_conductivity=sigma, prescribed_electric_potential={"z0": V, "z1": 0.0},
                thermal_conductivity=K, prescribed_temperature=fixed, initial_temperature=T0,
                temperature_tolerance=1e-9)
    args.update(kw)
    return solve_steady_temperature_joule_heat_3d(mesh, **args)


def test_a_constant_conductivity_takes_one_pass_equal_to_the_direct_solves():
    mesh, fixed = bar()
    r = solve(mesh, fixed, S0)
    e = solve_steady_electric_3d(mesh, electrical_conductivity=S0, prescribed_electric_potential={"z0": V, "z1": 0.0})
    h = solve_steady_heat_3d(mesh, thermal_conductivity=K, prescribed_temperature=fixed,
                             heat_source_density=np.asarray(e.joule_power_density))
    assert len(r.history) == 1
    np.testing.assert_array_equal(r.electric.electric_potential, e.electric_potential)
    np.testing.assert_array_equal(r.heat.temperature, h.temperature)


def test_the_converged_state_meets_the_stopping_test():
    mesh, fixed = bar()
    r = solve(mesh, fixed, model())
    last = r.history[-1]
    t, h = np.asarray(r.evaluation_temperature), np.asarray(r.heat.temperature)
    assert np.all(np.abs(h - t) <= 1e-9 + 1e-10 * np.maximum(np.abs(t), np.abs(h)))
    assert last.relative_electrical_conductivity_change <= 1e-10
    assert [i.iteration_count for i in r.history] == list(range(1, len(r.history) + 1))
    assert not r.evaluation_temperature.flags.writeable
    # the electric solve is the one at sigma(T_i)
    sigma = S0 / (1 + A * (np.asarray(t)[mesh.tets].mean(axis=1) - T0))
    np.testing.assert_allclose(r.electric.electrical_conductivity, sigma, rtol=1e-15)


def test_relaxation_one_converges_in_fewer_iterations():
    mesh, fixed = bar()
    assert len(solve(mesh, fixed, model(), relaxation_factor=1.0).history) < len(solve(mesh, fixed, model()).history)


def test_the_iteration_limit_raises_with_the_relaxed_next_state():
    mesh, fixed = bar()
    with pytest.raises(JouleConvergenceError) as err:
        solve(mesh, fixed, model(), iteration_limit=2)
    e = err.value
    assert len(e.history) == 2 and e.__cause__ is None and "did not converge after 2 iterations" in e.reason
    first = solve(mesh, fixed, model(), iteration_limit=1, temperature_tolerance=1e3, relative_tolerance=1.0)
    assert len(first.history) == 1                          # loose tolerances stop at once
    assert not e.last_temperature.flags.writeable and e.last_temperature.shape == (mesh.num_nodes,)


def test_a_trial_temperature_outside_the_model_range_raises_with_the_heat_solution():
    mesh, fixed = bar()
    with pytest.raises(JouleConvergenceError) as err:
        solve(mesh, fixed, model(hi=320.0))
    e = err.value
    assert isinstance(e.__cause__, ValueError) and "outside [250.0, 320.0] K" in str(e.__cause__)
    assert len(e.history) == 0 and e.last_temperature.max() > 320.0    # H(T_1), the failed trial


@pytest.mark.parametrize("kw, words", [
    ({"relaxation_factor": 1.5}, "relaxation_factor must be in (0, 1]"),
    ({"temperature_tolerance": -1.0}, "temperature_tolerance"),
    ({"iteration_limit": 0}, "iteration_limit"),
    ({"initial_temperature": np.zeros(3)}, "initial_temperature must be a finite scalar or (N,) array in K"),
])
def test_the_options_are_checked_first(kw, words):
    mesh, fixed = bar()
    with pytest.raises(ValueError, match=words.replace("(", r"\(").replace(")", r"\)").replace("]", r"\]")):
        solve(mesh, fixed, model(), **kw)


def test_a_heat_mesh_must_share_the_nodes_and_tetrahedra():
    mesh, fixed = bar()
    other = Mesh3D(mesh.nodes * 2, mesh.tets, tagged_faces=mesh.tagged_faces)
    with pytest.raises(ValueError, match="heat_mesh must have the nodes, tetrahedra and regions of mesh"):
        solve(mesh, fixed, model(), heat_mesh=other)


def test_a_text_value_is_refused():
    mesh, fixed = bar()
    with pytest.raises(TypeError):
        solve(mesh, fixed, model(), temperature_tolerance="1e-9 K")
