# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.compressible_flow: boundary conditions used outside their range are applied, refused or counted
(found in review after stage 1; docs/packages/galerkin/compressible_flow.md, Boundary conditions)."""
import warnings

import numpy as np
import pytest

import compressible_cases as cc
import galerkin.compressible_flow as cf
from galerkin.mesh import rectangle_mesh


def _tube(outlet, end_time=0.3, mach=2.0, **options):
    """M = ``mach`` flow (rho 1.4, p 1, c 1) through a 1 x 0.1 channel of 40 x 4 split squares: SupersonicInflow on
    the left, ``outlet`` on the right, slip walls."""
    mesh = rectangle_mesh(1.0, 0.1, 40, 4)
    bc = {"left": cf.SupersonicInflow(mass_density=1.4, prescribed_velocity=(mach, 0.0), pressure=1.0),
          "right": outlet, "bottom": cf.SlipWall(), "top": cf.SlipWall()}
    return cf.solve_compressible_flow_2d(mesh, gas=cc.UNIT_GAS, initial_mass_density=1.4,
                                         initial_velocity=(mach, 0.0), initial_pressure=1.0,
                                         boundary_conditions=bc, end_time=end_time, **options)


def test_subsonic_outflow_pressure_above_the_normal_shock_drives_a_shock_upstream():
    # at M 2 the normal-shock pressure ratio is 4.5: a back pressure of 10 must push a shock into the channel
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        high = _tube(cf.SubsonicOutflow(pressure=10.0))
    x = high.cell_centroids[:, 0]
    exit_cells = x > 0.9
    assert high.pressure[-1][exit_cells].mean() > 4.5
    assert high.ignored_outflow_pressure_edge_stages == 0
    # at 20 the gas behind the shock moves inward at 1.26 times the inflow's sound speed (Rankine-Hugoniot): the outflow,
    # which fixes only the pressure, takes in gas it does not determine. The flow breaks up at 0.263 s and it was
    # returned (its exit band at 177, 264 and 256 at courant numbers 0.5, 0.125 and 0.0625, refused at 0.25): it is
    # refused now
    with pytest.raises(cf.CompressibleFlowCollapseError, match=r"broke up at t = [\d.]+ s .* gas flows in through the "
                       r"SubsonicOutflow 'right'") as caught, warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _tube(cf.SubsonicOutflow(pressure=20.0))
    assert caught.value.quantity == "entropy" and caught.value.since < caught.value.time


def _shock_tube(pressure, nx, ny, end=0.6):
    mesh = rectangle_mesh(1.0, 0.1, nx, ny)
    bc = {"left": cf.SupersonicInflow(mass_density=1.4, prescribed_velocity=(2.0, 0.0), pressure=1.0),
          "right": cf.SubsonicOutflow(pressure=pressure), "bottom": cf.SlipWall(), "top": cf.SlipWall()}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return cf.solve_compressible_flow_2d(mesh, gas=cc.UNIT_GAS, initial_mass_density=1.4, initial_velocity=(2.0, 0.0),
                                             initial_pressure=1.0, boundary_conditions=bc, end_time=end)


def _rankine_hugoniot(ratio, gamma=1.4, speed=2.0):
    """(shock speed, gas speed behind, density behind) of a shock of pressure ratio ``ratio`` moving into the M 2 stream
    (rho 1.4, p 1, sound speed 1)."""
    mach = np.sqrt((gamma + 1) / (2 * gamma) * (ratio - 1) + 1)
    shock = speed - mach
    density = (gamma + 1) * mach ** 2 / ((gamma - 1) * mach ** 2 + 2)
    return shock, shock + (speed - shock) / density, 1.4 * density


@pytest.mark.parametrize("pressure", [6.0, 8.0])
def test_a_back_pressure_below_the_outflow_limit_drives_the_exact_shock(pressure):
    """P1 (registered before the results): below 8.734, where the gas behind the shock comes to rest, the back pressure
    drives a shock upstream at the Rankine-Hugoniot speed and the gas behind leaves. At 0.6 s on 40 x 4 and 80 x 8: the
    shock within two fine cells of 1 + u_s t and no further off on the finer mesh; the state behind within 1 % (speed:
    of the inflow's); the net flow at the outflow outward over the last tenth and inward only while the run starts (t <
    0.05 s); no broken state. Measured: shock 0.05 to 0.15 cells off, the state behind within 0.55 % (0.09 % fine)."""
    shock, behind, density = _rankine_hugoniot(pressure)
    errors = []
    for nx, ny in ((40, 4), (80, 8)):
        r = _shock_tube(pressure, nx, ny)
        c, p = r.cell_centroids, r.pressure[-1]
        middle = np.abs(c[:, 1] - 0.05) < 0.05 / ny + 1e-12
        order = np.argsort(c[middle, 0])
        x, line = c[middle, 0][order], p[middle][order]
        half = (1 + pressure) / 2
        k = np.flatnonzero((line[:-1] < half) & (line[1:] >= half))[0]
        at = x[k] + (half - line[k]) * (x[k + 1] - x[k]) / (line[k + 1] - line[k])
        errors.append(abs(at - (1 + shock * 0.6)))
        right = list(r.boundary_tags).index("right")
        flow = r.boundary_mass_flow_per_depth[:, right]
        assert flow[r.step_time >= 0.54].mean() > 0 and np.all(r.step_time[flow < 0] < 0.05)
        if nx == 80:
            back = (c[:, 0] > at + 0.05) & (c[:, 0] < 0.98)
            assert abs(p[back].mean() / pressure - 1) <= 0.01
            assert abs(r.density[-1][back].mean() / density - 1) <= 0.01
            assert abs(r.velocity[-1][back, 0].mean() - behind) <= 0.01 * 2.0
    assert errors[1] <= 0.025 and errors[1] <= errors[0] + 1e-12, errors


_INFLOW = cf.SupersonicInflow(mass_density=1.0, prescribed_velocity=(2.0, 0.0), pressure=1.0)


def test_a_broken_run_with_gas_entering_at_the_end_is_refused_and_one_without_is_warned():
    """_judge_broken_run: the state was found broken at 0.2 s; with a net inflow over the last tenth through the
    SubsonicOutflow, no answer; without one, a warning that names the time and the rule."""
    groups = [(None, _INFLOW, "left"), (None, cf.SubsonicOutflow(pressure=1.0), "right")]
    times = np.linspace(0.01, 1.0, 100)
    flows = np.stack([np.full(100, -1.0), np.r_[np.full(85, 1.0), np.full(15, -0.5)]], axis=1)     # inward from 0.86 s
    entering = cf._net_inflow(groups, times, flows, 0.0, 1.0, {"right": 1e-3})
    assert entering == pytest.approx({"right": 0.5})
    with pytest.raises(cf.CompressibleFlowCollapseError, match=r"broke up at t = 0.2 s \(its entropy .* gas flows in "
                       r"through the SubsonicOutflow 'right' \(0.5 kg/\(s m\) in\).* Move the outflow further away"):
        cf._judge_broken_run((0.2, "entropy"), entering, 1.0)
    flows[:, 1] = 1.0
    assert cf._net_inflow(groups, times, flows, 0.0, 1.0, {"right": 1e-3}) == {}
    with pytest.warns(RuntimeWarning, match=r"found broken up at t = 0.2 s by the entropy rule and is not at the end"):
        cf._judge_broken_run((0.2, "entropy"), {}, 1.0)


def test_a_trace_of_gas_entering_one_outflow_is_not_a_net_inflow():
    """5 kg/(s m) leave through one outflow and 1e-9 enter through another: below the 1e-3 of rho c times its length
    that counts an entering edge, so the broken run returns with its warning instead of a refusal."""
    groups = [(None, _INFLOW, "left"), (None, cf.SubsonicOutflow(pressure=1.0), "top"),
              (None, cf.SubsonicOutflow(pressure=1.0), "right")]
    times = np.linspace(0.01, 1.0, 100)
    flows = np.stack([np.full(100, -5.0), np.full(100, 5.0), np.full(100, -1e-9)], axis=1)
    entering = cf._net_inflow(groups, times, flows, 0.0, 1.0, {"top": 1e-4, "right": 1e-4})
    assert entering == {}
    with pytest.warns(RuntimeWarning, match=r"found broken up at t = 0.2 s"):
        cf._judge_broken_run((0.2, "entropy"), entering, 1.0)
    assert cf._net_inflow(groups, times, flows, 0.0, 1.0, {"top": 1e-4, "right": 1e-10}) == \
        pytest.approx({"right": 1e-9})


def test_the_net_inflow_is_a_mean_over_time_not_over_steps():
    """Over the last tenth (0.9, 1], one step of 0.091 s carries 1 kg/(s m) out and nine of 0.001 s carry 5 in: the
    mean over steps is 4.4 in, the mean over time 0.46 out, and the gas leaves."""
    groups = [(None, cf.SubsonicOutflow(pressure=1.0), "right")]
    times = np.r_[np.linspace(0.1, 0.9, 9), 0.991, np.linspace(0.992, 1.0, 9)]
    flows = np.r_[np.ones(9), 1.0, np.full(9, -5.0)][:, None]
    assert float(np.mean(flows[-10:])) == pytest.approx(-4.4)
    assert cf._net_inflow(groups, times, flows, 0.0, 1.0, {"right": 1e-3}) == {}
    flows[9] = 0.1                                          # the long step carries less out: now the gas enters
    assert cf._net_inflow(groups, times, flows, 0.0, 1.0, {"right": 1e-3}) == \
        pytest.approx({"right": (9 * 0.001 * 5 - 0.091 * 0.1) / 0.1})


@pytest.mark.parametrize("pressure,still", [(8.0, False), (8.5, False), (9.0, True), (10.0, True), (12.0, True)])
def test_a_backflow_warning_says_whether_gas_still_enters_at_the_end(pressure, still):
    """Below the 8.734 at which the gas behind the driven shock comes to rest, gas enters the outflow only while the
    shock settles, and the answer is the exact one; above it gas flows in on the whole to the end, and the answer
    is not determined (at 12 on 80 x 8 the largest pressure reaches 63.9 where 12 is right, with no broken state).
    The warning says so in the second case only."""
    mesh = rectangle_mesh(1.0, 0.1, 40, 4)
    bc = {"left": cf.SupersonicInflow(mass_density=1.4, prescribed_velocity=(2.0, 0.0), pressure=1.0),
          "right": cf.SubsonicOutflow(pressure=pressure), "bottom": cf.SlipWall(), "top": cf.SlipWall()}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = cf.solve_compressible_flow_2d(mesh, gas=cc.UNIT_GAS, initial_mass_density=1.4, initial_velocity=(2.0, 0.0),
                                          initial_pressure=1.0, boundary_conditions=bc, end_time=0.6)
    (words,) = [str(w.message) for w in caught if "gas entered through the outflow" in str(w.message)]
    assert ("still flows in on the whole" in words) == still
    assert ("right" in r.outflow_net_inflow_by_tag) == still
    assert not [w for w in caught if "found broken up" in str(w.message)]


def test_subsonic_outflow_pressure_below_the_normal_shock_is_counted_and_named():
    with pytest.warns(RuntimeWarning, match="'right'"):
        low = _tube(cf.SubsonicOutflow(pressure=2.0))
    assert low.ignored_outflow_pressure_edge_stages > 0
    assert np.allclose(low.pressure[-1], 1.0, rtol=1e-12)            # supersonic exit: pb has no effect


@pytest.mark.parametrize("direction", [(-1.0, 0.0), (0.0, 1.0)], ids=["outward", "along"])
def test_subsonic_inflow_direction_must_point_into_the_domain(direction):
    mesh = rectangle_mesh(1.0, 0.1, 10, 2)
    bc = {"left": cf.SubsonicInflow(total_pressure=1.2, total_temperature=1.0, flow_direction=direction),
          "right": cf.SubsonicOutflow(pressure=1.0), "bottom": cf.SlipWall(), "top": cf.SlipWall()}
    with pytest.raises(ValueError, match="'left'.*flow_direction"):
        cf.solve_compressible_flow_2d(mesh, gas=cc.UNIT_GAS, initial_mass_density=1.0, initial_velocity=(0.1, 0.0),
                                      initial_pressure=1.0, boundary_conditions=bc, end_time=0.01)


def _channel_options(**changes):
    mesh = rectangle_mesh(1.0, 0.1, 10, 2)
    bc = {"left": cf.SupersonicInflow(mass_density=1.4, prescribed_velocity=(2.0, 0.0), pressure=1.0),
          "right": cf.SupersonicOutflow(), "bottom": cf.SlipWall(), "top": cf.SlipWall()}
    options = dict(gas=cc.UNIT_GAS, initial_mass_density=1.4, initial_velocity=(2.0, 0.0), initial_pressure=1.0,
                   boundary_conditions=bc, end_time=0.01)
    options.update(changes)
    return mesh, options


def test_inputs_refused_before_stepping():
    mesh, options = _channel_options()
    for bad in ([0.005, float("nan")], [float("inf")]):
        with pytest.raises(ValueError, match="output_times"):
            cf.solve_compressible_flow_2d(mesh, **{**options, "output_times": bad})
    for bad in (2.0, (5.0,), [1.0, 2.0, 3.0]):
        with pytest.raises(TypeError, match="initial_velocity"):
            cf.solve_compressible_flow_2d(mesh, **{**options, "initial_velocity": bad})
    for bad in (0, -1, 2.5, True, "10"):
        with pytest.raises((TypeError, ValueError), match="max_steps"):
            cf.solve_compressible_flow_2d(mesh, **{**options, "max_steps": bad})


def test_supersonic_inflow_given_a_subsonic_state_warns_with_its_tag():
    mesh, options = _channel_options()
    options["boundary_conditions"]["left"] = cf.SupersonicInflow(mass_density=1.4, prescribed_velocity=(0.5, 0.0),
                                                                 pressure=1.0)
    with pytest.warns(RuntimeWarning, match="SupersonicInflow 'left'"):
        cf.solve_compressible_flow_2d(mesh, **{**options, "initial_velocity": (0.5, 0.0)})


def test_subsonic_outflow_backflow_is_counted():
    mesh = rectangle_mesh(1.0, 0.1, 10, 2)
    bc = {"left": cf.SlipWall(), "right": cf.SubsonicOutflow(pressure=1.0), "bottom": cf.SlipWall(),
          "top": cf.SlipWall()}
    # the words say why it matters: the entering gas is not determined, so the answer depends on it
    with pytest.warns(RuntimeWarning, match="SubsonicOutflow 'right': gas entered through the outflow at .* the "
                                            "temperature and speed of the gas that enters are not determined"):
        result = cf.solve_compressible_flow_2d(mesh, gas=cc.UNIT_GAS, initial_mass_density=1.0,
                                               initial_velocity=(-0.3, 0.0), initial_pressure=1.0,
                                               boundary_conditions=bc, end_time=0.05)
    assert result.outflow_backflow_edge_stages > 0
    forward = cf.solve_compressible_flow_2d(mesh, gas=cc.UNIT_GAS, initial_mass_density=1.0,
                                            initial_velocity=(0.3, 0.0), initial_pressure=1.0,
                                            boundary_conditions={**bc, "left": cf.SupersonicOutflow()},
                                            end_time=0.05)
    assert forward.outflow_backflow_edge_stages == 0


@pytest.mark.parametrize("mach,warned", [(0.001, True), (0.05, True), (0.5, False)])
def test_low_mach_flow_is_warned(mach, warned):
    mesh = rectangle_mesh(1.0, 1.0, 4, 4)
    side = cf.Periodic(tags=("left", "right"), translation=(1.0, 0.0))
    bc = {"left": side, "right": side, "bottom": cf.SlipWall(), "top": cf.SlipWall()}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        cf.solve_compressible_flow_2d(mesh, gas=cc.UNIT_GAS, initial_mass_density=1.0,
                                      initial_velocity=(mach * np.sqrt(1.4), 0.0), initial_pressure=1.0,
                                      boundary_conditions=bc, end_time=0.01)
    low = [w for w in caught if "Mach" in str(w.message) and issubclass(w.category, RuntimeWarning)]
    assert bool(low) == warned


def _shock_position(result):
    """x where the channel-mean pressure first rises halfway from the inflow pressure to its largest value."""
    x, p = result.cell_centroids[:, 0], result.pressure[-1]
    columns = np.unique(np.round(x, 9))
    mean = np.array([p[np.isclose(x, c)].mean() for c in columns])
    half = 0.5 * (1.0 + mean.max())
    k = int(np.argmax(mean > half))
    return float(columns[k - 1] + (columns[k] - columns[k - 1]) * (half - mean[k - 1]) / (mean[k] - mean[k - 1]))


def _back_pressure_row(factor, remedy, end):
    # M 2, p 1, c 1: the normal-shock pressure is 4.5; with pb a little above it a shock forms at the exit and moves
    # upstream at s = u - c sqrt(1 + (pb - 1)(gamma + 1)/(2 gamma)) (it leaves pb behind it). With the carbuncle
    # remedy on, HLLE holds a shock driven by up to about 1.03 times the normal-shock pressure at the exit (the
    # page's limitation), so 1.02 runs without it
    pb = factor * 4.5
    result = _tube(cf.SubsonicOutflow(pressure=pb), end_time=end, carbuncle_remedy=remedy)
    speed = 2.0 - np.sqrt(1.0 + (pb - 1.0) * 2.4 / 2.8)
    exact = 1.0 + speed * end
    x = result.cell_centroids[:, 0]
    assert result.ignored_outflow_pressure_edge_stages == 0
    assert abs(result.pressure[-1][x > 0.975].mean() / pb - 1) <= 0.05
    assert abs(_shock_position(result) - exact) <= 2 * 0.025


def test_back_pressure_just_above_the_normal_shock_moves_the_shock_upstream():
    # three rows in one test (each below 30 s alone; the slow list)
    for factor, remedy, end in ((1.02, False, 6.0), (1.05, True, 3.0), (1.1, True, 3.0)):
        _back_pressure_row(factor, remedy, end)


@pytest.mark.slow
def test_nozzle_started_supersonic_takes_the_shock_its_back_pressure_needs(record_property):
    # pb/p0 = 0.752 holds a normal shock at x = 6.93 (area 1.0369) and a subsonic exit at M 0.640 (quasi-1D
    # theory, gamma 1.4, exit area ratio 1.156); the nozzle starts from the supersonic quasi-1D flow
    size = 0.1
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result, mesh = cc.nozzle(size, 30.0, outlet=cf.SubsonicOutflow(pressure=0.752))
    x = result.cell_centroids[:, 0]
    area = cc.cell_areas(mesh)
    band = x > 10.0 - size
    mach = float(np.sum(area[band] * result.mach_number[-1][band]) / np.sum(area[band]))
    record_property("exit_mach", mach)
    record_property("steps", result.step_count)
    assert abs(mach / 0.6400 - 1) <= 5e-2



def _stuck_tube(mach, factor, nx, ny, end, width=0.1, density=1.4):
    """M ``mach`` (rho ``density``, p 1) through a 1 x ``width`` channel of nx x ny split rectangles, a
    SubsonicOutflow at ``factor`` times the normal-shock pressure; the run's warnings."""
    pb = factor * (1.0 + 2.8 / 2.4 * (mach * mach - 1.0))
    mesh = rectangle_mesh(1.0, width, nx, ny)
    speed = mach * np.sqrt(1.4 / density)
    bc = {"left": cf.SupersonicInflow(mass_density=density, prescribed_velocity=(speed, 0.0), pressure=1.0),
          "right": cf.SubsonicOutflow(pressure=pb), "bottom": cf.SlipWall(), "top": cf.SlipWall()}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        cf.solve_compressible_flow_2d(mesh, gas=cc.UNIT_GAS, initial_mass_density=density,
                                      initial_velocity=(speed, 0.0), initial_pressure=1.0, boundary_conditions=bc,
                                      end_time=end)
    return [str(w.message) for w in caught if "may be held at the exit" in str(w.message)]


# a shock driven by a back pressure just above the normal-shock value can stay in the cells at the exit on a coarse
# mesh (the carbuncle remedy's HLLE); judged from the final state: supersonic gas within two cell layers of a
# SubsonicOutflow whose pressure is above its normal-shock pressure
def test_a_shock_held_at_the_exit_is_warned_and_a_stop_at_the_inlet_says_why():
    # the back-pressure diagnostics in one test (each part below 30 s alone; the slow list)
    for mach, factor, nx, ny, end in ((2.0, 1.05, 20, 1, 3.0), (2.0, 1.05, 20, 2, 3.0), (1.2, 1.05, 40, 2, 6.0)):
        messages = _stuck_tube(mach, factor, nx, ny, end)
        assert messages and "'right'" in messages[0], (mach, factor, nx, ny)
    # found in review, silent before: 1 x 0.05 channel of 40 x 2 squares, rho 1, 1.02 times the shock pressure; the
    # shock stays at 0.977 (M 2, exact 0.909 at t = 4) and 0.981 (M 1.2, exact 0.847 at t = 12)
    for mach, end in ((2.0, 4.0), (1.2, 12.0)):
        messages = _stuck_tube(mach, 1.02, 40, 2, end, width=0.05, density=1.0)
        assert messages and "'right'" in messages[0], (mach, end)
    # M 2 at 20 times the inflow pressure: the shock leaves through the supersonic inlet, which then fixes a state
    # the subsonic channel cannot take. The flow breaks up either way: whether a density <= 0 stops the run or broken-up gas
    # is found first depends on the rounding of the processor; both refusals name that cause
    with pytest.raises((cf.CompressibleFlowPositivityError, cf.CompressibleFlowCollapseError),
                       match="SupersonicInflow 'left' is no longer supersonic"):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            _tube(cf.SubsonicOutflow(pressure=20.0), end_time=1.5)


def test_a_shock_that_moves_or_a_supersonic_exit_is_not_warned():
    # the rows in one test (each below 30 s alone; the slow list)
    for mach, factor, nx, ny, end in ((2.0, 1.1, 40, 2, 3.0), (2.0, 1.1, 40, 4, 3.0), (2.0, 1.05, 80, 4, 3.0),
                                      (2.0, 0.9, 40, 2, 1.0)):
        assert _stuck_tube(mach, factor, nx, ny, end) == [], (mach, factor, nx, ny)
    # a supersonic exit just below the shock pressure (the pressure has no effect; only that is warned)
    assert _stuck_tube(2.0, 0.98, 40, 2, 1.0, width=0.05, density=1.0) == []


def test_misuse_counts_per_tag_add_up_to_the_totals():
    mesh = rectangle_mesh(1.0, 0.1, 10, 2)
    bc = {"left": cf.SupersonicOutflow(), "right": cf.SubsonicOutflow(pressure=1.0), "bottom": cf.SlipWall(),
          "top": cf.SlipWall()}
    backward = cf.solve_compressible_flow_2d(mesh, gas=cc.UNIT_GAS, initial_mass_density=1.0,
                                             initial_velocity=(-0.3, 0.0), initial_pressure=1.0,
                                             boundary_conditions=bc, end_time=0.05)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ignored = _tube(cf.SubsonicOutflow(pressure=2.0))
    inflow = cf.SubsonicInflow(total_pressure=1.0, total_temperature=1.0, flow_direction=(1.0, 0.0))
    pushed = cf.solve_compressible_flow_2d(mesh, gas=cc.UNIT_GAS, initial_mass_density=1.0,
                                           initial_velocity=(-0.3, 0.0), initial_pressure=1.2,
                                           boundary_conditions={**bc, "left": inflow}, end_time=0.05)
    for result in (backward, ignored, pushed):
        by_tag = result.misuse_edge_stages_by_tag
        for name in ("extrapolated_inflow_edge_stages", "clipped_inflow_edge_stages",
                     "ignored_outflow_pressure_edge_stages", "outflow_backflow_edge_stages"):
            assert sum(by_tag[name].values()) == getattr(result, name), name
    assert set(backward.misuse_edge_stages_by_tag["outflow_backflow_edge_stages"]) == {"right"}
    assert backward.outflow_backflow_edge_stages > 0
    assert set(ignored.misuse_edge_stages_by_tag["ignored_outflow_pressure_edge_stages"]) == {"right"}
    assert pushed.clipped_inflow_edge_stages > 0
    assert set(pushed.misuse_edge_stages_by_tag["clipped_inflow_edge_stages"]) == {"left"}


def test_misuse_counts_per_tag_at_every_saved_time():
    # cumulative per-tag counts at each saved time, so a caller can tell whether a count grew in the last interval
    mesh = rectangle_mesh(1.0, 0.1, 10, 2)
    bc = {"left": cf.SupersonicOutflow(), "right": cf.SubsonicOutflow(pressure=1.0), "bottom": cf.SlipWall(),
          "top": cf.SlipWall()}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = cf.solve_compressible_flow_2d(mesh, gas=cc.UNIT_GAS, initial_mass_density=1.0,
                                               initial_velocity=(-0.3, 0.0), initial_pressure=1.0,
                                               boundary_conditions=bc, end_time=0.05, output_times=[0.01, 0.03])
    at = result.misuse_edge_stages_by_tag_at_times
    assert len(at) == len(result.time) == 4
    name = "outflow_backflow_edge_stages"
    assert dict(at[0][name]) == {} and dict(at[-1][name]) == dict(result.misuse_edge_stages_by_tag[name])
    counts = [at[k][name].get("right", 0) for k in range(4)]
    assert counts == sorted(counts) and counts[-1] > counts[1] > 0


# gas entering a SubsonicOutflow faster than sound: all four characteristics enter and the outflow gives only its
# pressure, so the answer is not determined by the boundary; refused when it lasts for half of the last tenth

def _entering_duct(mach, axisymmetric):
    # a uniform stream moving in -y: it enters through the top and leaves through the bottom, both SubsonicOutflow
    # at the stream's own pressure, so the ghosts equal the inside state and the stream stays uniform
    mesh = rectangle_mesh(0.1, 0.4, 2, 8)
    gas = cf.IdealGas(heat_capacity_ratio=1.4, specific_gas_constant=1.0 / 1.4)
    bc = {"top": cf.SubsonicOutflow(pressure=1.0), "bottom": cf.SubsonicOutflow(pressure=1.0), "right": cf.SlipWall()}
    if not axisymmetric:
        bc["left"] = cf.SlipWall()
    return cf.solve_compressible_flow_2d(mesh, gas=gas, initial_mass_density=1.4, initial_velocity=(0.0, -mach),
                                         initial_pressure=1.0, boundary_conditions=bc, end_time=0.1,
                                         coordinate_system="axisymmetric" if axisymmetric else "cartesian")


@pytest.mark.parametrize("axisymmetric", [False, True])
def test_gas_entering_an_outflow_faster_than_sound_is_refused_and_only_that_outflow_named(axisymmetric):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with pytest.raises(cf.CompressibleFlowCollapseError, match="the boundary does not determine the answer") as e:
            _entering_duct(1.5, axisymmetric)
    words = str(e.value)
    assert "SubsonicOutflow 'top' (at Mach 1.5, Mach 1 or faster for 100% of that time" in words
    assert "'bottom'" not in words
    assert e.value.quantity == "outflow entry Mach"


@pytest.mark.parametrize("axisymmetric", [False, True])
def test_gas_entering_an_outflow_below_the_sound_speed_is_not_refused(axisymmetric):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = _entering_duct(0.5, axisymmetric)
    assert "top" in r.outflow_net_inflow_by_tag
    words = [str(w.message) for w in caught if "gas entered through the outflow" in str(w.message)]
    assert words and not any("faster than sound" in w for w in words)


def test_an_entry_faster_than_sound_once_is_named_in_the_backflow_warning(monkeypatch):
    calls = []
    real = cf._outflow_entry_mach

    def early(geo, U, g, groups):
        calls.append(1)
        found = real(geo, U, g, groups)
        return {tag: 1.25 for tag in found} if len(calls) <= 3 else found   # three early steps, then the truth

    monkeypatch.setattr(cf, "_outflow_entry_mach", early)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        _entering_duct(0.5, False)
    words = [str(w.message) for w in caught if "SubsonicOutflow 'top': gas entered" in str(w.message)]
    assert words and "once entered at Mach 1.25 (t = " in words[0]


def test_the_share_of_supersonic_entry_is_a_share_of_time_not_of_steps():
    # over the last tenth (0.9, 1.0]: 0.08 of it in one long subsonic step, 0.02 in twenty short supersonic steps
    times = [0.9, 0.98] + [0.98 + 0.001 * k for k in range(1, 21)]
    entry = [{"out": 0.5}, {"out": 0.5}] + [{"out": 1.2}] * 20
    assert cf._supersonic_entry(times, entry, 0.0, 1.0, {"out": 1.0}) == {}
    # the same steps faster than sound for 0.08 of the 0.1: refused
    entry = [{"out": 0.5}, {"out": 1.2}] + [{"out": 0.5}] * 20
    share, mach = cf._supersonic_entry(times, entry, 0.0, 1.0, {"out": 1.0})["out"]
    assert share == pytest.approx(0.8) and mach == 1.2
    # one step's spike is not refused, and an outflow without a lasting inflow is not judged
    entry = [{"out": 0.5}] * 21 + [{"out": 9.0}]
    assert cf._supersonic_entry(times, entry, 0.0, 1.0, {"out": 1.0}) == {}
    entry = [{"out": 1.2}] * 22
    assert cf._supersonic_entry(times, entry, 0.0, 1.0, {}) == {}
    # two outflows, one bad: only the bad one is returned
    entry = [{"a": 1.2, "b": 0.3}] * 22
    assert set(cf._supersonic_entry(times, entry, 0.0, 1.0, {"a": 1.0, "b": 1.0})) == {"a"}
