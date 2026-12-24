"""The private resume file of the explicit integrator (_solve(_checkpoint=...), galerkin._explicit_resume): a run
interrupted and resumed from its file is bit-identical to an uninterrupted one, across a contact in progress with
friction and across a plastic impact; a file of another run is refused."""

import numpy as np
import pytest

import explicit_pair_contact_cases as cases
from galerkin import _explicit_plasticity as xp
from galerkin import _explicit_resume
from galerkin import explicit_dynamics3d as ed
from galerkin.mesh3d import box_mesh

FIELDS = ("time", "displacement", "velocity", "kinetic_energy", "strain_energy", "external_work",
          "energy_balance_error", "linear_momentum", "angular_momentum", "impulse", "time_step", "stable_time_step",
          "contact_force", "contact_energy", "frictional_dissipated_energy", "minimum_gap", "plastic_dissipated_energy",
          "equivalent_plastic_strain", "pressure", "contact_impulse", "contact_frequency")


class _Stop(Exception):
    pass


def _cubes(time=None, **extra):
    """Two cubes meeting off-centre with friction 0.3 (in contact over most of the run)."""
    s = 0.1
    a, b = box_mesh(s, s, s, 3, 3, 3), box_mesh(s, s, s, 4, 4, 4)
    mesh, (_, ob) = cases.join((a, (0, 0, 0), "a"), (b, (s + 1e-4, 0.03, 0.02), "b"))
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:ob, 0], v0[ob:, 0] = 1.0, -1.0
    return ed._solve(mesh, youngs_modulus=1e7, poisson_ratio=0.3, mass_density=1000.0,
                     time=np.linspace(0, 3e-3, 31) if time is None else time, initial_velocity=v0,
                     contact={("a_x1", "b_x0"): ed.SurfacePair3D(friction_coefficient=0.3)}, **extra)


def _plastic_bar(**extra):
    """A copper bar hitting a rigid wall at 227 m/s (the page's plasticity example, shorter): plastic flow and contact
    in progress at the interruption."""
    mesh = box_mesh(3.2e-3, 3.2e-3, 32.4e-3, 2, 2, 10)
    mesh.nodes[:, 2] += 1e-9
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:, 2] = -227.0
    law = ed.J2Plasticity(yield_stress=400e6, hardening=xp.LinearHardening(isotropic_hardening_modulus=100e6))
    return ed._solve(mesh, youngs_modulus=117e9, poisson_ratio=0.35, mass_density=8930.0,
                     time=np.linspace(0.0, 8e-6, 9), model=law, initial_velocity=v0,
                     contact={"z0": ed.RigidPlane3D([0.0, 0.0, 0.0], [0.0, 0.0, 1.0])}, **extra)


def _interrupted(run, path, at):
    """Run with a resume file written at every checked state, stopped at the at-th step; then the resumed run and
    the number of steps it took itself."""
    count = [0]

    def stop(t, u, v):
        count[0] += 1
        if count[0] == at:
            raise _Stop
    with pytest.raises(_Stop):
        run(_checkpoint=(path, 0.0), _hook=stop)
    assert path.exists()
    taken = [0]
    resumed = run(_checkpoint=(path, 0.0), _hook=lambda t, u, v: taken.__setitem__(0, taken[0] + 1))
    return resumed, taken[0]


@pytest.mark.parametrize("run, at", [(_cubes, 25), (_plastic_bar, 30)], ids=["pairs with friction", "plastic impact"])
def test_a_resumed_run_is_bit_identical_to_an_uninterrupted_one(tmp_path, run, at):
    whole = run()
    resumed, taken = _interrupted(run, tmp_path/"resume.pkl", at)
    assert 0 < taken < whole.step_count                               # it started from the file, not from time[0]
    assert resumed.step_count == whole.step_count and resumed.rollback_count == whole.rollback_count
    for name in FIELDS:
        assert np.array_equal(getattr(resumed, name), getattr(whole, name), equal_nan=True), name
    assert resumed.largest_energy_balance_error == whole.largest_energy_balance_error
    if run is _cubes:
        assert np.nanmin(whole.minimum_gap) < 0 and whole.frictional_dissipated_energy[-1] > 0
    else:
        assert np.max(whole.equivalent_plastic_strain[-1]) > 0.1


def test_a_resume_file_of_another_run_is_refused(tmp_path):
    path = tmp_path/"resume.pkl"
    _interrupted(_cubes, path, 25)
    with pytest.raises(_explicit_resume.ResumeMismatchError, match="another engine version, machine or run"):
        _cubes(time=np.linspace(0, 3e-3, 61), _checkpoint=(path, 0.0))
