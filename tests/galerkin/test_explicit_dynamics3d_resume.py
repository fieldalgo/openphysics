"""The private resume file of the explicit integrator (_solve(_checkpoint=...), galerkin._explicit_resume): a run
interrupted and resumed from its file is bit-identical to an uninterrupted one, across a contact in progress with
friction and across a plastic impact, also when the second run is another process; a file of another run, of
another engine source or of another format is refused, the last two before anything is unpickled."""

import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import explicit_pair_contact_cases as cases
from galerkin import _explicit_plasticity as xp
from galerkin import _explicit_resume
from galerkin import explicit_dynamics3d as ed
from galerkin.mesh3d import Mesh3D, box_mesh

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


def test_a_resume_file_is_refused_after_any_source_of_the_package_changed(tmp_path, monkeypatch):
    """The signature covers every .py file of the package, not only the integrator's: a resume file written before
    a change of the elastic law's file (which explicit_dynamics3d imports) is refused by a package copy with that
    one file changed by a comment."""
    path = tmp_path/"resume.pkl"
    _interrupted(_cubes, path, 25)
    copy = tmp_path/"galerkin"
    shutil.copytree(_explicit_resume.ROOT, copy, ignore=shutil.ignore_patterns("__pycache__", "*.so", "*.pyd"))
    monkeypatch.setattr(_explicit_resume, "ROOT", copy)
    _cubes(_checkpoint=(path, 0.0))                                   # the unchanged copy: resumed, not refused
    path.unlink()
    _interrupted(_cubes, path, 25)
    changed = copy/"_elasticity3d.py"
    changed.write_text(changed.read_text(encoding="utf-8") + "\n# changed\n", encoding="utf-8")
    with pytest.raises(_explicit_resume.ResumeMismatchError, match="another engine version, machine or run"):
        _cubes(_checkpoint=(path, 0.0))


def test_a_file_of_another_format_is_refused_by_its_header_before_unpickling(tmp_path, monkeypatch):
    """The header names the format; a file of another one is refused by name and the unpickler is never built."""
    path = tmp_path/"resume.pkl"
    path.write_bytes(b"galerkin-explicit-resume-1 0123\n" + b"not a pickle")

    def never(*args, **kwargs):
        raise AssertionError("unpickled before the header was checked")
    monkeypatch.setattr(_explicit_resume, "_Unpickler", never)
    with pytest.raises(_explicit_resume.ResumeMismatchError, match="galerkin-explicit-resume-1"):
        _cubes(_checkpoint=(path, 0.0))
    path.write_bytes(b"\x80\x05" + b"x"*400)                        # an old file: a bare pickle, no header line
    with pytest.raises(_explicit_resume.ResumeMismatchError, match="not a resume file of this engine format"):
        _cubes(_checkpoint=(path, 0.0))


_SECOND = """
import sys
sys.path.insert(0, sys.argv[2])
import numpy as np
import test_explicit_dynamics3d_resume as t
taken = [0]
r = t._cubes(_checkpoint=(sys.argv[1], 0.0), _hook=lambda *a: taken.__setitem__(0, taken[0] + 1))
np.savez(sys.argv[1] + ".npz", taken=taken[0], **{name: getattr(r, name) for name in t.FIELDS})
"""


def test_a_run_resumed_in_another_process_is_bit_identical(tmp_path):
    """Stopped in this process, resumed in a fresh one from the file alone (nothing shared in memory)."""
    path = tmp_path/"resume.pkl"
    _interrupted(_cubes, path, 25)
    here = Path(__file__).resolve().parent
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([str(Path(_explicit_resume.ROOT).parent)] + sys.path))
    subprocess.run([sys.executable, "-c", _SECOND, str(path), str(here)], check=True, env=env, timeout=600)
    other = np.load(str(path) + ".npz")
    whole = _cubes()
    assert 0 < int(other["taken"]) < whole.step_count                 # it started from the file
    for name in FIELDS:
        assert np.array_equal(other[name], getattr(whole, name), equal_nan=True), name


def _bar(mesh=None, pull=None):
    """A bar of two materials (1e8 Pa below, 1e7 Pa above) held at z = 0 and pulled on z1 by a traction."""
    if mesh is None:
        mesh = box_mesh(0.01, 0.01, 0.08, 2, 2, 8)
        centre = mesh.nodes[mesh.tets].mean(axis=1)[:, 2]
        mesh = Mesh3D(mesh.nodes, mesh.tets, tagged_faces=mesh.tagged_faces, regions=(centre > 0.04).astype(int),
                      region_names=["stiff", "soft"])
    pull = (lambda x, t: np.tile([0.0, 0.0, 1e4], (len(x), 1))) if pull is None else pull
    z0 = np.unique(mesh.tagged_faces["z0"])
    return lambda **extra: ed._solve(
        mesh, youngs_modulus={"stiff": 1e8, "soft": 1e7}, poisson_ratio=0.3, mass_density=1000.0,
        time=np.linspace(0.0, 2e-3, 11), traction={"z1": pull},
        prescribed_displacement={(int(k), c): 0.0 for k in z0 for c in range(3)}, **extra)


def _factory(value):
    return lambda x, t: np.tile([0.0, 0.0, value], (len(x), 1))


#: a module-level value read by a load (_global_pull)
PULL = 1e4


def _global_pull(x, t):
    return np.tile([0.0, 0.0, PULL], (len(x), 1))


def _helper():
    return PULL


def _helper_pull(x, t):
    """A load that reads PULL through a helper of this module."""
    return np.tile([0.0, 0.0, _helper()], (len(x), 1))


class _GlobalPull:
    """A callable object whose __call__ reads PULL."""

    def __call__(self, x, t):
        return np.tile([0.0, 0.0, PULL], (len(x), 1))


class _MethodPull:
    """A callable object whose __call__ reads PULL through another of its methods."""

    def value(self):
        return PULL

    def __call__(self, x, t):
        return np.tile([0.0, 0.0, self.value()], (len(x), 1))


class _Pull:
    def __init__(self, value):
        self.value = value

    def __call__(self, x, t):
        return np.tile([0.0, 0.0, self.value], (len(x), 1))


def _swapped_regions():
    mesh = box_mesh(0.01, 0.01, 0.08, 2, 2, 8)
    centre = mesh.nodes[mesh.tets].mean(axis=1)[:, 2]
    return Mesh3D(mesh.nodes, mesh.tets, tagged_faces=mesh.tagged_faces, regions=(centre <= 0.04).astype(int),
                  region_names=["stiff", "soft"])


def _moved_tag():
    """The mesh of _bar with the tags z1 and x1 swapped: the traction pulls on a side."""
    mesh = _swapped_regions()
    tags = dict(mesh.tagged_faces)
    tags["z1"], tags["x1"] = tags["x1"], tags["z1"]
    return Mesh3D(mesh.nodes, mesh.tets, tagged_faces=tags, regions=1 - mesh.regions, region_names=["stiff", "soft"])


@pytest.mark.parametrize("first, second", [
    (lambda: _bar(), lambda: _bar(mesh=_swapped_regions())),
    (lambda: _bar(), lambda: _bar(mesh=_moved_tag())),
    (lambda: _bar(pull=_factory(1e4)), lambda: _bar(pull=_factory(2e4))),
    (lambda: _bar(pull=_Pull(1e4)), lambda: _bar(pull=_Pull(2e4))),
], ids=["regions swapped", "a face tag moved", "a value in a closure", "an attribute of a callable object"])
def test_a_file_of_a_run_that_differs_only_inside_the_mesh_or_a_load_is_refused(tmp_path, first, second):
    """A review found these accepted, with the end displacement 37 to 44 % off: the signature now covers the mesh's
    regions and tags, and a callable's code, defaults, closure and attributes."""
    path = tmp_path/"resume.pkl"
    run = first()
    _interrupted(run, path, 30)
    path.unlink()
    with pytest.raises(_Stop):                                       # the file of the first run, interrupted
        count = [0]

        def stop(t, u, v):
            count[0] += 1
            if count[0] == 30:
                raise _Stop
        run(_checkpoint=(path, 0.0), _hook=stop)
    assert first()(_checkpoint=(path, 0.0)).step_count > 0            # the same inputs, built again: resumed
    path.unlink()
    with pytest.raises(_Stop):
        count[0] = 0
        run(_checkpoint=(path, 0.0), _hook=stop)
    with pytest.raises(_explicit_resume.ResumeMismatchError, match="another engine version, machine or run"):
        second()(_checkpoint=(path, 0.0))


@pytest.mark.parametrize("load", [_global_pull, _helper_pull, _GlobalPull(), _MethodPull()],
                         ids=["read by the load", "read by a helper", "read by a callable object's __call__",
                              "read by another method of a callable object"])
def test_a_file_is_refused_when_a_module_level_number_a_load_reads_changed(tmp_path, monkeypatch, load):
    """The load reads PULL; the rechecks of the review found 1e4 then 2e4 accepted (0.811e-4 m against 1.437e-4),
    first read by the load, then through a helper and through a callable object."""
    path = tmp_path/"resume.pkl"
    _interrupted(_bar(pull=load), path, 30)
    path.unlink()
    count = [0]

    def stop(t, u, v):
        count[0] += 1
        if count[0] == 30:
            raise _Stop
    with pytest.raises(_Stop):
        _bar(pull=load)(_checkpoint=(path, 0.0), _hook=stop)
    monkeypatch.setattr(sys.modules[__name__], "PULL", 2e4)
    with pytest.raises(_explicit_resume.ResumeMismatchError, match="another engine version, machine or run"):
        _bar(pull=load)(_checkpoint=(path, 0.0))


def test_a_resumed_run_gives_again_the_warnings_of_its_first_part(tmp_path):
    """A plane that jumps at 1e-5 s warns in the whole run; a run resumed after the jump warns too."""
    mesh = box_mesh(0.01, 0.01, 0.01, 2, 2, 2)
    mesh.nodes[:, 2] += 1e-6
    plane = ed.RigidPlane3D([0.0, 0.0, 0.0], [0.0, 0.0, 1.0],
                            displacement=lambda t: [0.0, 0.0, 0.0] if t < 1e-5 else [0.0, 0.0, -2e-2])

    def run(**extra):
        return ed._solve(mesh, youngs_modulus=1e7, poisson_ratio=0.3, mass_density=1000.0,
                         time=np.linspace(0.0, 2e-5, 5), contact={"z0": plane}, **extra)
    import warnings
    with pytest.warns(ed.ContactStepWarning, match="moves"):
        whole = run()
    path = tmp_path/"resume.pkl"
    times = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with pytest.raises(_Stop):
            def stop(t, u, v):
                times.append(float(t))
                if t > 1.5e-5:
                    raise _Stop
            run(_checkpoint=(path, 0.0), _hook=stop)
    with pytest.warns(ed.ContactStepWarning, match="moves") as caught:
        resumed = run(_checkpoint=(path, 0.0))
    assert sum(isinstance(w.message, ed.ContactStepWarning) and "moves" in str(w.message) for w in caught) == 1
    assert resumed.step_count == whole.step_count
    assert np.array_equal(resumed.displacement, whole.displacement)


def test_a_cut_resume_file_is_named_as_damaged(tmp_path):
    path = tmp_path/"resume.pkl"
    _interrupted(_cubes, path, 25)
    data = path.read_bytes()
    path.write_bytes(data[:len(data)//2])
    with pytest.raises(_explicit_resume.ResumeDamagedError, match="damaged"):
        _cubes(_checkpoint=(path, 0.0))
