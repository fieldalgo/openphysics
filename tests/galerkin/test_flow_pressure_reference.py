# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The flow solvers' stop does not depend on the pressure reference (galerkin._flow_residual), default-run part.

A constant pressure p0, given as the traction -p0 n on every traction tag, cancels in the residual but filled the
momentum scale |B^T| |p| + |load|: on the registration's 2D channel the velocity was off by 1.8e-2 at p0 = 1e7 Pa
and by 0.75 at 1e9 and 1e11 (the Stokes start passed). The momentum part is now measured against the pressure
from its median, with the rows' rounding floor; L = F / (1e-10 S_dyn) bands the result (silent to 100, warned to
1e4, refused above), and a flow at rest passes at any L.

Gates (registered): H1, H1', H2, H3 and H4 on the channel at every p0 and on the 3D direct case at 0, 1e5 and
1e11 Pa; H8 (rest) on the channel at every p0 and in 3D at 0, 1e5 and 1e11 Pa. The slow part is
test_flow_pressure_reference_table.py.
"""
import warnings

import numpy as np
import pytest

import flow_pressure_reference_cases as fc
from galerkin import _flow_residual, _rounding_floor
from galerkin import navier_stokes as ns

EPS = float(np.finfo(float).eps)


def _independent_level(problem, u, pressure):
    """L = FACTOR eps S_abs / (TOL S_dyn) from the solver's own arrays at the accepted iterate, written out here."""
    n_u = 2 * problem.n2
    free = np.setdiff1d(np.arange(n_u), np.concatenate([problem.fixed, problem.fixed + problem.n2]))
    C = problem.oseen(u)
    ref = np.full(pressure.shape, np.median(pressure))           # the channel is one connected region
    shifted = problem.load - problem.B.T @ ref
    own = abs(problem.A) @ np.abs(u) + abs(C) @ np.abs(u)
    s_abs = (own + abs(problem.B.T) @ np.abs(pressure) + np.abs(problem.load))[free].max()
    s_dyn = (own + abs(problem.B.T) @ np.abs(pressure - ref) + np.abs(shifted))[free].max()
    return 100.0 * EPS * s_abs / (1e-10 * s_dyn)


def test_h4_the_channel_meets_the_bands_at_every_pressure_level(record_property):
    rows = fc.table("navier_stokes")
    record_property("h4_channel", fc.markdown("navier_stokes", rows))
    print("\n".join(fc.markdown("navier_stokes", rows)))
    problems = [f"{r.p0:.0e}: {p}" for r in rows for p in fc.band_problems(r)]
    assert not problems, problems
    # H1': rounding_level is L, computed here from the solver's arrays (to rounding)
    for r in rows:
        if r.outcome == "refused":
            continue
        mesh, kwargs = fc.channel(r.p0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", _flow_residual.FlowRoundingWarning)       # counted in the table
            problem, u, pressure, *_ = ns._solve(mesh, **kwargs)
        level = _independent_level(problem, u, pressure)
        assert abs(problem.rounding_level - level) <= 1e-12 * level, (r.p0, problem.rounding_level, level)


def _rest_velocity_bound(problem, u, pressure):
    """10 u_F, u_F = F / min over the free rows of diag(A): the velocity the floor can drive against viscosity."""
    n_u = 2 * problem.n2
    free = np.setdiff1d(np.arange(n_u), np.concatenate([problem.fixed, problem.fixed + problem.n2]))
    s_abs = (abs(problem.A) @ np.abs(u) + abs(problem.oseen(u)) @ np.abs(u) + abs(problem.B.T) @ np.abs(pressure)
             + np.abs(problem.load))[free].max()
    return 10 * _rounding_floor.FACTOR * EPS * s_abs / problem.A.diagonal()[free].min()


@pytest.mark.parametrize("p0", fc.LEVELS)
def test_h8_the_channel_at_rest_is_accepted_at_any_level(p0):
    mesh, kwargs = fc.channel(p0, rest=True)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        problem, u, pressure, *_ = ns._solve(mesh, **kwargs)
    bound = _rest_velocity_bound(problem, u, pressure)
    print(f"rest p0 {p0:.0e}: L {problem.rounding_level:.3g}, max|u| {np.abs(u).max():.2e} <= {bound:.2e}")
    assert np.abs(u).max() <= bound


@pytest.mark.parametrize("p0", (0.0, 1e5, 1e11))
def test_h4_the_3d_direct_case_meets_the_bands(p0):
    reference = fc.row("navier_stokes3d direct", 0.0)
    r = fc.row("navier_stokes3d direct", p0, (reference.u, reference.p))
    print(fc.markdown("navier_stokes3d direct", [r])[0])
    assert not fc.band_problems(r)


@pytest.mark.parametrize("p0", (0.0, 1e5, 1e11))
def test_h8_the_3d_direct_case_at_rest_is_accepted(p0):
    from galerkin import navier_stokes3d as ns3
    from galerkin.navier_stokes3d import solve_navier_stokes_3d
    mesh, kwargs = fc.plane3d(p0, rest=True)
    captured = {}
    original = ns3._iterate

    def spy(system, *args, **kw):
        out = original(system, *args, **kw)
        captured["system"] = system
        return out
    ns3._iterate = spy
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            result = solve_navier_stokes_3d(mesh, **kwargs)
    finally:
        ns3._iterate = original
    system = captured["system"]
    problem, setup = system.problem, system.setup
    u, pressure, free = np.asarray(result.velocity).ravel(), np.asarray(result.pressure), setup.free
    s_abs = (abs(problem.A) @ np.abs(u) + abs(problem.B.T) @ np.abs(pressure) + np.abs(setup.load))[free].max()
    bound = 10 * _rounding_floor.FACTOR * EPS * s_abs / problem.A.diagonal()[free].min()
    print(f"3D rest p0 {p0:.0e}: L {result.rounding_level:.3g}, max|u| {np.abs(u).max():.2e} <= {bound:.2e}")
    assert np.abs(u).max() <= bound


def test_the_bands_and_the_rest_rule_of_the_shared_check():
    def state(level, rest=False):
        return _flow_residual.Rounding(level, rest, 1e7, 0.3)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert _flow_residual.check(state(100.0), 1e-10, "N/m") == 100.0          # silent up to 100
        assert _flow_residual.check(state(1e10, rest=True), 1e-10, "N/m") == 1e10  # at rest: any level
    with pytest.warns(_flow_residual.FlowRoundingWarning, match="rounding_level 101.*gauge pressure"):
        _flow_residual.check(state(101.0), 1e-10, "N/m")
    with pytest.warns(_flow_residual.FlowRoundingWarning):
        _flow_residual.check(state(1e4), 1e-10, "N/m")
    with pytest.raises(ValueError, match="rounding_level 1e\\+04.*gauge pressure"):
        _flow_residual.check(state(1.0001e4), 1e-10, "N/m")
    assert _rounding_floor.FLOW_WARN_EXCESS == 100.0 and _rounding_floor.FLOW_REFUSE_EXCESS == 1e4


def test_each_connected_region_has_its_own_reference():
    # two triangles that share no node, and a node no cell uses
    cells = np.array([[0, 1, 2], [3, 4, 5]])
    groups = _flow_residual.pressure_groups(cells, 7)
    assert [g.tolist() for g in groups] == [[0, 1, 2], [3, 4, 5]]
    pressure = np.array([1e5, 1e5 + 1.0, 1e5 + 3.0, 2e7, 2e7 - 2.0, 2e7 + 5.0, 9.0])
    ref = _flow_residual.reference(pressure, groups)
    assert ref.tolist() == [1e5 + 1.0] * 3 + [2e7] * 3 + [0.0]


def test_every_flow_solver_exports_the_one_warning():
    import galerkin.level_set as ls
    import galerkin.navier_stokes3d as ns3
    import galerkin.non_newtonian as nn
    import galerkin.transient_navier_stokes as tns
    import galerkin.transient_navier_stokes3d as tns3
    for module in (ns, nn, ns3, tns, tns3, ls):
        assert module.FlowRoundingWarning is _flow_residual.FlowRoundingWarning, module.__name__
        assert "FlowRoundingWarning" in module.__all__
    assert issubclass(_flow_residual.FlowRoundingWarning, UserWarning)


def test_the_solvers_without_a_traction_record_their_level():
    # The 2D transient and two-phase solvers' tests hold no traction case (H4 states it): their smallest cases (the
    # result-surface lid cavity, the one-step bubble of test_level_set_flow) record a normal level, with no warning.
    import stokes_cases as cases
    import level_set_cases as c
    from galerkin.level_set import solve_two_phase_flow
    from galerkin.transient_navier_stokes import solve_transient_navier_stokes
    mesh = cases.box_mesh(1.0, 1.0, 4, 4)
    lid = lambda x, y, t: np.stack([np.where((x > 0) & (x < 1), 1.0, 0.0), 0 * x], axis=-1)   # noqa: E731
    walls = {tag: (0.0, 0.0) for tag in ("left", "right", "bottom", "top")}
    with warnings.catch_warnings():
        warnings.simplefilter("error", _flow_residual.FlowRoundingWarning)
        transient = solve_transient_navier_stokes(
            mesh, mass_density=1.0, dynamic_viscosity=0.05, time=np.linspace(0.0, 0.2, 5),
            initial_velocity=lambda x, y: np.zeros(np.shape(x) + (2,)), prescribed_velocity=dict(walls, top=lid))
        two_phase = solve_two_phase_flow(
            c.crossed_mesh(20, 20), time=[0.0, 0.01], initial_level_set=c.circle(0.5, 0.5, 0.25),
            mass_density=(1.0, 1.0), dynamic_viscosity=(0.1, 0.1), surface_tension=1.0, prescribed_velocity=walls)
    for result in (transient, two_phase):
        assert isinstance(result.rounding_level, float) and 0.0 < result.rounding_level <= 1.0, result.rounding_level
