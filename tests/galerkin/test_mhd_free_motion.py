# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady MHD flows with a rigid motion that neither a held velocity nor an induced current resists are refused.

They used to return an arbitrary velocity, up to 1e21 m/s. What the current does hold is solved: its velocity is that of
the balance between the push and the Lorentz force.
"""
import warnings

import mhd_cases as cases
import numpy as np
import pytest

from galerkin import _mhd_common as common, mhd, mhd3d
from galerkin.mesh import rectangle_mesh
from galerkin.mesh3d import box_mesh
from galerkin.mhd import solve_mhd_flow
from galerkin.mhd3d import MhdSteadyStatesWarning, solve_mhd_flow_3d

SLIP = {"z0": (None, None, 0.0), "y0": (None, 0.0, None)}                   # free along x alone
SHORTED = {"y0": 0.0, "y1": 0.0}


def box(field, held=None, n=2, **more):
    arguments = dict(mass_density=0.0, dynamic_viscosity=1.0, electrical_conductivity=1.0, magnetic_flux_density=field,
                     prescribed_velocity=held, traction={"x1": (1.0, 0.0, 0.0)})
    return solve_mhd_flow_3d(box_mesh(1.0, 1.0, 1.0, n, n, n), **{**arguments, **more})


def test_a_field_does_not_hold_the_motion_along_itself():
    with pytest.raises(ValueError, match="nothing holds a uniform velocity along x of the fluid"):
        box((5.0, 0.0, 0.0), SLIP, prescribed_electric_potential=SHORTED)
    with pytest.raises(ValueError, match="nothing holds a uniform velocity along z of the fluid"):
        box((0.0, 0.0, 5.0), prescribed_electric_potential=SHORTED)


def test_a_field_does_not_hold_the_motion_across_itself_between_insulating_walls():
    with pytest.raises(ValueError, match="nothing holds a uniform velocity along x of the fluid"):
        box((0.0, 0.0, 5.0), SLIP)
    with pytest.raises(ValueError, match="uniform velocity along x or a uniform velocity along y or a uniform velocity "
                                         "along z or a rotation about z of the fluid"):
        box((0.0, 0.0, 5.0))


@pytest.mark.parametrize("conditions", [dict(prescribed_electric_potential=SHORTED),
                                        dict(wall_sheet_conductance={f: 1e6 for f in ("x0", "x1", "y0", "y1")})])
@pytest.mark.parametrize("strength", [1e-2, 5.0])
def test_a_field_holds_the_motion_whose_current_returns(conditions, strength):
    """A body force that is uniform balances sigma B^2 u without any viscous stress: u = f/(sigma B^2)."""
    result = box((0.0, 0.0, strength), SLIP, traction=None, body_force_density=(1.0, 0.0, 0.0), **conditions)
    exact = np.array([1.0/strength**2, 0.0, 0.0])
    if "wall_sheet_conductance" in conditions:                           # the walls' own resistance is about 1e-6
        assert np.allclose(result.velocity, exact, atol=1e-5/strength**2)
    else:
        assert np.allclose(result.velocity, exact, atol=1e-9/strength**2)


def test_no_field_and_no_conductivity_hold_nothing():
    for more in (dict(field=(0.0, 0.0, 0.0)), dict(field=(0.0, 0.0, 5.0), electrical_conductivity=0.0)):
        with pytest.raises(ValueError, match="nothing holds a uniform velocity along x of the fluid"):
            box(held=SLIP, prescribed_electric_potential=SHORTED, **more)


@pytest.mark.parametrize("n", [2, 4])
def test_a_resistance_that_only_the_mesh_makes_does_not_count(n):
    """Along x nothing changes in Bz(y), so a potential balances u x B exactly; the elements hold it only nearly."""
    def across(p):
        return np.stack([0*p[:, 0], 0*p[:, 0], 5+4*np.sin(3*p[:, 1])], axis=1)

    def along(p):
        return np.stack([0*p[:, 0], 0*p[:, 0], 5+0.05*np.sin(3*p[:, 0])], axis=1)
    with pytest.raises(ValueError, match="nothing holds a uniform velocity along x of the fluid"):
        box(across, SLIP, n)
    assert 1e3 < np.abs(box(along, SLIP, n).velocity).max() < 1e4                # 1 % along the motion does hold it


def plane(field, held=None, **more):
    arguments = dict(mass_density=0.0, dynamic_viscosity=1.0, electrical_conductivity=1.0, magnetic_flux_density=field,
                     prescribed_velocity=held, body_force_density=(1.0, 0.0))
    return solve_mhd_flow(cases.square(4), **{**arguments, **more})


def test_a_plane_flow_across_a_field_in_its_plane_needs_a_return_for_the_current():
    with pytest.raises(ValueError, match="uniform velocity along x or a uniform velocity along y of the fluid"):
        plane((0.0, 3.0, 0.0))                                                    # no net current: E = -u x B
    with pytest.raises(ValueError, match="nothing holds a uniform velocity along y of the fluid"):
        plane((0.0, 3.0, 0.0), spanwise_electric_field=0.0)


def test_a_plane_flow_across_a_normal_field():
    with pytest.raises(ValueError, match="uniform velocity along x or a uniform velocity along y or a rotation about z"):
        plane((0.0, 0.0, 3.0))
    result = plane((0.0, 0.0, 3.0), prescribed_electric_potential={s: 0.0 for s in cases.SIDES})
    assert np.all(np.isfinite(result.velocity)) and np.abs(result.velocity).max() < 1.0


@pytest.mark.parametrize("hartmann", [3e2, 1e3, 1e5])
def test_a_strong_field_at_an_angle_does_not_hide_the_motion_along_itself(hartmann):
    """The rounding of the resisted motions, 1e-16 of a power that grows with B^2, used to pass for a resistance."""
    for angle in np.linspace(0.1, 3.0, 12):
        with pytest.raises(ValueError, match="nothing holds a uniform velocity along "):
            plane((hartmann*np.cos(angle), hartmann*np.sin(angle), 0.0), spanwise_electric_field=0.0)
    everywhere = {f: 0.0 for f in cases.FACES}
    for seed in range(6):
        direction = np.random.default_rng(seed).normal(size=3)
        field = tuple(hartmann*direction/np.linalg.norm(direction))
        with pytest.raises(ValueError, match="nothing holds a uniform velocity along "):
            box(field, prescribed_electric_potential=everywhere)


def test_a_velocity_that_rounding_has_taken_is_refused():
    """No velocity, electrode or wall holds the liquid, only what its field varies by. At 0.3 % the solve gave a velocity of which
    rounding decided some percent; at 10 % it keeps its digits. Under a uniform pressure the liquid is at rest: nothing is lost."""
    def field(share):
        slope = np.array([[1.0, 2.0, 0.0], [-1.0, 0.5, 1.0], [0.5, 0.0, -1.5]])
        return lambda p: 100.0*(np.array([0.36, 0.48, 0.8])+share*(p-0.5)@slope.T)
    push = dict(traction=None, body_force_density=(1.0, 2.0, 3.0))
    with pytest.raises(ValueError, match="current that alone holds the fluid as a whole is too weak.*prescribed_velocity"):
        box(field(3e-3), **push)
    assert np.isfinite(box(field(0.1), **push).velocity).all()
    pressed = {f"{axis}{side}": tuple(np.eye(3)["xyz".index(axis)]*(1.0-2.0*side)) for axis in "xyz" for side in (0, 1)}
    assert np.abs(box(field(3e-3), traction=pressed).velocity).max() < 1e-5


def test_a_flow_with_inertia_that_a_weak_current_holds_tells_of_its_other_steady_state(monkeypatch):
    """Two sides pushed in a weak field between short-circuited walls: the iteration comes to 102 m/s, and from other multiples of
    that velocity to 1,272 or 2,214 m/s. All satisfy the equations; which one comes back is a matter of the start. Without inertia there is
    one."""
    pushed = dict(prescribed_electric_potential={f: 0.0 for f in ("x0", "x1", "y0", "y1")},
                  traction={"x1": (30.0, 9.0, 0.0), "y0": (0.0, 15.0, 6.0)})
    with pytest.warns(MhdSteadyStatesWarning, match="more than one steady state.*Which one comes back") as seen:
        first = box((0.0, 0.0, 0.3), SLIP, mass_density=0.1, **pushed)
    (told,) = [w.message for w in seen if isinstance(w.message, MhdSteadyStatesWarning)]
    top = np.abs(first.velocity).max()
    assert abs(told.other_velocity-top) > 0.01*top
    states = []
    for start in (-1.0, common.STARTS[1]):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            again = box((0.0, 0.0, 0.3), SLIP, mass_density=0.1, initial_velocity=start*first.velocity, **pushed)
        assert again.newton_residuals[-1] <= 1e-12
        states.append(np.abs(again.velocity).max())
    assert min(abs(np.array(states)/told.other_velocity-1)) < 1e-9
    # from the answer itself the iteration is short, and it is told again: that is how a user goes on from a known flow
    with pytest.warns(MhdSteadyStatesWarning, match="more than one steady state.*the two are far apart, inertia decides"):
        again = box((0.0, 0.0, 0.3), SLIP, mass_density=0.1, initial_velocity=first.velocity, **pushed)
    assert len(again.newton_residuals) < common.STATES_FROM
    # a further solve that runs out of memory costs the answer nothing, and the warning says that it is not known
    original = common._iterate

    def short_of_memory(coupled, start, known=None):
        if known is not None:
            raise MemoryError
        return original(coupled, start)
    monkeypatch.setattr(common, "_iterate", short_of_memory)
    with pytest.warns(MhdSteadyStatesWarning, match="is not known: a solve from another start ran out of memory"):
        kept = box((0.0, 0.0, 0.3), SLIP, mass_density=0.1, **pushed)
    assert np.array_equal(kept.velocity, first.velocity)
    monkeypatch.undo()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        box((0.0, 0.0, 0.3), SLIP, **pushed)


#: two flows that came back unstable without a word while only other starts were tried
PUSHED_PLANE = dict(mass_density=8.332e-3, dynamic_viscosity=0.641, electrical_conductivity=1.0,
                    magnetic_flux_density=(0.0, 0.0, 0.09767), traction={"left": (4.798, -2.721), "top": (-0.7143, -0.5055)},
                    body_force_density=(1.418, 3.038), prescribed_electric_potential={"left": 0.0, "right": 0.0})
PUSHED_BOX = dict(mass_density=1.237, dynamic_viscosity=2.129, electrical_conductivity=1.0,
                  magnetic_flux_density=(0.2011, -0.0092, -0.2008),
                  prescribed_velocity={"x0": (0.0, None, None), "x1": (0.0, None, None), "y1": (None, 0.0, None)},
                  traction={"y0": (-0.0387, 1.661, -1.311), "z1": (-105.9, -30.72, 14.0)},
                  prescribed_electric_potential={f: 0.0 for f in ("x0", "x1", "y0", "y1", "z1")})


def parts(monkeypatch, module, solve):
    """(answer, flow, electric, velocity unknowns) of a solve."""
    seen = []
    monkeypatch.setattr(module, "warn_steady_states", lambda flow, electric, solution, *_a, **_k: seen.append(
        (flow, electric, solution[0])))
    result = solve()
    monkeypatch.undo()
    return (result, *seen[0])


def left_after(flow, electric, u, step, count):
    """Backward Euler steps of ``step`` seconds from u and a millionth of a random velocity: the distance from u after each."""
    coupled, mass, size = common._Coupled(flow, electric), flow.mass(), np.max(abs(u))
    nudge = np.zeros(len(u))
    nudge[flow.free] = np.random.default_rng(0).standard_normal(len(flow.free))*1e-6*size
    v, out = u+nudge, []
    for _ in range(count):
        old = v
        for _newton in range(4):
            convection = flow.oseen(v)
            v = coupled.solve(coupled.linear+convection+flow.newton(v)+mass/step, flow.load+convection@v+mass@old/step)[0]
        out.append(np.max(abs(v-u))/size)
    return out


@pytest.mark.parametrize("kind", ["plane", "box"])
def test_an_unstable_steady_state_is_named_and_time_leaves_it(monkeypatch, kind):
    def solve():
        return (solve_mhd_flow(rectangle_mesh(1.0, 0.4315, 2, 5, "alternating"), **PUSHED_PLANE) if kind == "plane" else
                solve_mhd_flow_3d(box_mesh(1.0, 0.4366, 1.238, 2, 2, 2, "alternating"), **PUSHED_BOX))
    solves, original = [], common._iterate
    monkeypatch.setattr(common, "_iterate", lambda *a, **k: solves.append(1) or original(*a, **k))
    with pytest.warns(MhdSteadyStatesWarning, match="is unstable on this mesh: a small disturbance of it grows in time, by a factor of e in") as seen:
        solve()
    (told,) = [w.message for w in seen if isinstance(w.message, MhdSteadyStatesWarning)]
    assert told.unstable and told.other_velocity is None and len(solves) == 1                     # no other state is sought
    monkeypatch.undo()
    _result, flow, electric, u = parts(monkeypatch, mhd if kind == "plane" else mhd3d, solve)
    times = common._Coupled(flow, electric).slowest(u)
    worst = np.max(-(1/times).real)
    assert worst == pytest.approx(common._Coupled(flow, electric).grows(u)) and worst > 0
    away = left_after(flow, electric, u, 0.2/worst, 40)
    assert away[-1] > 100*away[0]


def test_a_stable_steady_state_is_not_left_and_its_warning_says_so(monkeypatch):
    pushed = dict(prescribed_electric_potential={f: 0.0 for f in ("x0", "x1", "y0", "y1")}, mass_density=0.1,
                  traction={"x1": (30.0, 9.0, 0.0), "y0": (0.0, 15.0, 6.0)})
    with pytest.warns(MhdSteadyStatesWarning, match="more than one steady state.*The one returned is stable on this mesh") as seen:
        box((0.0, 0.0, 0.3), SLIP, **pushed)
    assert not any(getattr(w.message, "unstable", False) for w in seen)
    _result, flow, electric, u = parts(monkeypatch, mhd3d, lambda: box((0.0, 0.0, 0.3), SLIP, **pushed))
    away = left_after(flow, electric, u, 3*np.max(common._Coupled(flow, electric).slowest(u).real), 6)
    assert away[-1] < 0.05*away[0]
    # where the eigenvalues are not found, the other starts alone answer
    monkeypatch.setattr(common, "eigs", lambda *_a, **_k: (_ for _ in ()).throw(MemoryError))
    with pytest.warns(MhdSteadyStatesWarning, match="more than one steady state") as seen:
        box((0.0, 0.0, 0.3), SLIP, **pushed)
    assert "is stable" not in str(seen[-1].message)


@pytest.mark.parametrize("density", [0.5, 200.0])
def test_a_uniform_disturbance_dies_by_the_field_alone(monkeypatch, density):
    """u = f/(sigma B^2) along x between short-circuited sides: a uniform disturbance has neither viscous stress nor inertia but
    its own, and dies out in rho/(sigma B^2)."""
    def solve():
        return box((0.0, 0.0, 2.0), SLIP, traction=None, body_force_density=(1.0, 0.0, 0.0), mass_density=density,
                   prescribed_electric_potential=SHORTED)
    result, flow, electric, u = parts(monkeypatch, mhd3d, solve)
    assert np.allclose(result.velocity, [0.25, 0.0, 0.0], atol=1e-9)
    times = common._Coupled(flow, electric).slowest(u)
    assert np.min(abs(times-density/4.0)) < 1e-6*density/4.0


def test_only_a_flow_that_could_have_another_steady_state_is_solved_again(monkeypatch):
    solves = []
    original = common._iterate
    monkeypatch.setattr(common, "_iterate", lambda *a: solves.append(1) or original(*a))
    shorted = {f: 0.0 for f in ("x0", "x1", "y0", "y1")}
    few = box((0.0, 0.0, 5.0), SLIP, mass_density=0.1, prescribed_electric_potential=shorted)      # held by the current, few iterations
    assert len(few.newton_residuals) < common.STATES_FROM and len(solves) == 1
    solves.clear()
    held = {f: (0.0, 0.0, 0.0) for f in ("y0", "y1")}                                               # held by walls, with inertia
    box((0.0, 0.0, 0.3), held, mass_density=0.1, prescribed_electric_potential={"x0": 0.0, "x1": 0.0})
    assert len(solves) == 1
