# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The error of the time steps that FewStepsWarning tells, against all modes of the same mesh integrated exactly.

The modes come from a dense eigenvalue problem; the solver finds its few from its own factor."""
import warnings

import numpy as np
import pytest
from scipy import linalg

from galerkin import _time_step_error3d as step_error3d
from galerkin import structural_transient3d as transient
from galerkin.mesh3d import Mesh3D, box_mesh

E, NU, RHO = 70e9, 0.3, 2700.


def angle():
    """An L of 40 by 40 mm, 8 mm thick, held at the foot (z0)."""
    box = box_mesh(.04, .008, .04, 10, 2, 10)
    middle = box.nodes[box.tets].mean(1)
    cells = (np.floor(middle/.004) + .5)*.004
    used, tets = np.unique(box.tets[(cells[:, 0] < .008) | (cells[:, 2] > .032)], return_inverse=True)
    nodes = box.nodes[used]
    mesh = Mesh3D(nodes, tets.reshape(-1, 4))
    wound = np.concatenate([mesh.tets[:, c] for c in ([1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1])])             # outward
    outer = {tuple(f) for f in np.sort(mesh.boundary_faces(), axis=1).tolist()}
    faces = wound[[tuple(f) in outer for f in np.sort(wound, axis=1).tolist()]]
    foot, tip = np.all(nodes[faces][:, :, 2] < 1e-9, axis=1), np.all(nodes[faces][:, :, 0] > .04 - 1e-9, axis=1)
    return Mesh3D(nodes, mesh.tets, tagged_faces={"z0": faces[foot], "x1": faces[tip], "rest": faces[~foot & ~tip]})


class Exact:
    """Every mode of the mesh under a load of fixed shape: constant, or linear between the times."""

    def __init__(self, mesh, held, traction):
        system = transient._Dynamics(mesh, E, NU, RHO, held, 0., 0., None)
        self.free, self.system = system.free, system
        w2, self.phi = linalg.eigh(system.kf.toarray(), system.mf.toarray())
        self.w = np.sqrt(w2)
        self.force = transient._Loads(mesh, system.volumes, 1, None, traction).constant.ravel()
        self.push = self.phi.T @ self.force[self.free]
        self.foot = [3*mesh.boundary["z0"] + c for c in range(3)]

    def step_load(self, t):
        """Displacement (T, N, 3) and the summed reaction (T, 3) of the foot."""
        wave = np.cos(np.outer(t, self.w))
        q, a = (1 - wave)*self.push/self.w**2, wave*self.push
        u = np.zeros((len(t), len(self.force)))
        u[:, self.free] = q @ self.phi.T
        rows = [((self.system.k[n].sum(0) @ self.phi), (self.system.m[n].sum(0) @ self.phi), self.force[n].sum()) for n in self.foot]
        return u.reshape(len(t), -1, 3), np.column_stack([q @ np.ravel(k) + a @ np.ravel(m) - f for k, m, f in rows])


def solved(mesh, held, traction, time, **more):
    """The result, its FewStepsWarning or None, and the StepError."""
    found, original = [], step_error3d.step_error
    with warnings.catch_warnings(record=True) as caught, pytest.MonkeyPatch.context() as patch:
        warnings.simplefilter("always")
        patch.setattr(step_error3d, "step_error", lambda *a: found.append(original(*a)) or found[-1])
        result = transient.solve_structural_transient_3d(mesh, youngs_modulus=E, poisson_ratio=NU, mass_density=RHO, prescribed_displacement=held,
                                                         traction=traction, time=time, **more)
    told = [w.message for w in caught if w.category is transient.FewStepsWarning]
    return result, told[0] if told else None, found[0]


@pytest.fixture(scope="module")
def body():
    mesh = angle()
    held = {(int(n), c): 0. for n in mesh.boundary["z0"] for c in range(3)}
    traction = {"x1": (2e5, 3e4, -1e5)}
    return mesh, held, traction, Exact(mesh, held, traction)


@pytest.mark.parametrize("number, periods", [(6, 3), (20, 8), (40, 15), (60, 2)])
def test_the_error_of_every_mode_is_found(body, number, periods):
    mesh, held, traction, exact = body
    time = np.linspace(0, periods*2*np.pi/exact.w[0], number*periods + 1)
    result, told, found = solved(mesh, held, traction, time)
    u, _ = exact.step_load(time)
    size = np.linalg.norm(u, axis=2).max()
    off = np.linalg.norm(result.displacement - u, axis=2).max()/size
    assert found.displacement == pytest.approx(off, abs=.01)
    assert found.largest == pytest.approx(abs(np.linalg.norm(result.displacement, axis=2).max()/size - 1), abs=.01)
    _, fine = exact.step_load(np.linspace(0, time[-1], 16*(len(time) - 1) + 1))
    peak = np.linalg.norm(fine, axis=1).max()
    got = np.linalg.norm(result.reaction_force[:, mesh.boundary["z0"]].sum(1), axis=1).max()
    assert found.reaction == pytest.approx(abs(got/peak - 1), abs=.06) and found.support == "z0"
    assert (told is not None) == (number < 10 or off > transient.HISTORY_ERROR or found.reaction > transient.REACTION_ERROR)
    if off > transient.HISTORY_ERROR:
        assert told.history_error == found.displacement
        again = np.linspace(0, time[-1], int(np.ceil(time[-1]/told.time_step)) + 1)
        u, _ = exact.step_load(again)
        assert np.linalg.norm(solved(mesh, held, traction, again)[0].displacement - u, axis=2).max() < .12*size


def test_a_reaction_is_told_where_the_displacement_is_right(body):
    """Damping of 20 % that grows with the stiffness: the displacement is right at 11 steps per period, the first peak of the reaction is not.
    Against the same path with every step cut in 32."""
    mesh, held, _, exact = body
    traction = {"x1": (0., 0., -1e5)}
    time = np.linspace(0, 2*2*np.pi/exact.w[0], 23)
    damping = dict(stiffness_proportional_damping_coefficient=.4/exact.w[0])
    result, told, found = solved(mesh, held, traction, time, **damping)
    near, _, _ = solved(mesh, held, traction, np.linspace(0, time[-1], 22*32 + 1), **damping)
    peak, got = (np.linalg.norm(x.reaction_force[:, mesh.boundary["z0"]].sum(1), axis=1).max() for x in (near, result))
    off = np.linalg.norm(result.displacement - near.displacement[::32], axis=2).max()/np.linalg.norm(near.displacement, axis=2).max()
    true = abs(got/peak - 1)
    assert true > .1 and off < .1
    assert "the largest support reaction, on 'z0', is off by about" in str(told) and told.reaction_error == pytest.approx(true, abs=.02)
    assert "late" not in str(told) and told.history_error == pytest.approx(off, abs=.01)


def test_a_load_that_varies_is_followed(body):
    """A pulse of a quarter of the first period, given at the times: the same path with every step cut in 16, the load linear in between."""
    mesh, held, traction, exact = body
    period = 2*np.pi/exact.w[0]
    time = np.linspace(0, 6*period, 6*16 + 1)
    history = np.maximum(0, np.sin(np.pi*time/(period/4)))*(time < period/4)
    fine = np.linspace(0, 6*period, 6*16*16 + 1)
    pull = np.array(traction["x1"])
    result, told, found = solved(mesh, held, {"x1": history[:, None]*pull}, time)
    near, _, _ = solved(mesh, held, {"x1": np.interp(fine, time, history)[:, None]*pull}, fine, sample_indices=range(0, len(fine), 16))
    size = np.linalg.norm(near.displacement, axis=2).max()
    off = np.linalg.norm(result.displacement - near.displacement, axis=2).max()/size
    assert off > .2 and found.displacement == pytest.approx(off, abs=.02) and told.history_error == found.displacement


def test_unequal_steps_and_damping(body):
    """A grid whose steps change eightfold, against one with every step cut in 16."""
    mesh, held, traction, exact = body
    period = 2*np.pi/exact.w[0]
    time = np.concatenate([[0], np.cumsum(np.tile([period/40, period/5, period/15], 20))])
    cut = (time[:-1, None] + np.diff(time)[:, None]*np.arange(16)/16).ravel()
    fine = np.append(cut, time[-1])
    damping = dict(mass_proportional_damping_coefficient=.02*exact.w[0], stiffness_proportional_damping_coefficient=.02/exact.w[0])
    result, _, found = solved(mesh, held, traction, time, **damping)
    near, _, _ = solved(mesh, held, traction, fine, sample_indices=range(0, len(fine), 16), **damping)
    off = np.linalg.norm(result.displacement - near.displacement, axis=2).max()/np.linalg.norm(near.displacement, axis=2).max()
    assert off > .05 and found.displacement == pytest.approx(off, abs=.02)


def test_a_body_without_supports(body):
    """Its rigid motion is exact with any step; what is judged is the deformation. Without a supporting boundary there is no reaction."""
    mesh = box_mesh(.1, .01, .01, 8, 2, 2)
    _, told, found = solved(mesh, {}, {"x1": (0., 0., -1e5)}, np.linspace(0, 4e-3, 41))
    assert found.reaction == 0. and found.support is None and told.reaction_error is None and found.displacement > .2


def test_modes_that_do_not_carry_the_motion_are_not_used(body, monkeypatch):
    """With two vectors the last state is missed: the lag at the one period is told, as before."""
    mesh, held, traction, exact = body
    monkeypatch.setattr(step_error3d, "MOST", 2)
    monkeypatch.setattr(step_error3d, "FIRST", 2)
    time = np.linspace(0, 20*2*np.pi/exact.w[0], 401)
    result, told, found = solved(mesh, held, traction, time)
    assert found is None and told.history_error > .2 and told.reaction_error is None
