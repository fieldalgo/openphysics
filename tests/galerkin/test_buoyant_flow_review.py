# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.buoyant_flow: the fixes from the independent review of 2026-12-23 (one section per item), each with
the case that showed the defect."""
import numpy as np
import pytest

import buoyant_flow_cases as cases
from galerkin.buoyant_flow import solve_buoyant_flow
from galerkin.mesh import Mesh, rectangle_mesh


def _channel(n=16):
    m = rectangle_mesh(2, 1, n, n // 2)
    mesh = Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges, np.zeros(len(m.triangles), dtype=int), ["fluid"])
    return cases.split_fluid_corners(mesh, [0])


COMMON = dict(fluid_regions="fluid", mass_density=1.0, dynamic_viscosity=0.1, isobaric_expansion_coefficient=1e-3,
              thermal_conductivity=1.0, volumetric_heat_capacity=1.0, reference_temperature=0.0,
              gravitational_acceleration=(0.0, -1000.0), prescribed_temperature={"left": 1.0, "right": 0.0})


def _parabola(scale):
    return lambda x, y: np.stack([scale * 4 * y * (1 - y), 0 * y], axis=-1)


# ---------------------------------------------------------------------------------- 1. net flux, enclosed part

def test_1_a_net_flux_through_a_fully_prescribed_boundary_is_refused():
    # the review's case: 4y(1-y) in, half of it out; it converged before, to a wrong flow (max |u| 4.27)
    with pytest.raises(ValueError, match=r"must carry zero net flux \(it carries -3\.333e-01 m\^2/s"):
        solve_buoyant_flow(_channel(), prescribed_velocity={"top": (0.0, 0.0), "bottom": (0.0, 0.0),
                                                            "left": _parabola(1.0), "right": _parabola(0.5)}, **COMMON)


def test_1_a_balanced_through_flow_still_solves():
    result = solve_buoyant_flow(_channel(), prescribed_velocity={"top": (0.0, 0.0), "bottom": (0.0, 0.0),
                                                                 "left": _parabola(1.0), "right": _parabola(1.0)},
                                **COMMON)
    assert result.continuation[-1][3] and result.fluid_parts[0]["enclosed"]


def test_1_the_check_is_per_fluid_part_and_names_the_part():
    mesh = cases.glazing_mesh()
    data = cases.glazing_data(1e4)
    # gap 2's top pushes fluid in (zero at its corners), and gap 2 has no way out
    inside = lambda x: (x > cases.PANE_RIGHT + 1e-9) & (x < cases.GLAZING_WIDTH - 1e-9)      # noqa: E731
    data["prescribed_velocity"]["top_open"] = lambda x, y: np.stack([0 * x, -0.01 * inside(x)], axis=-1)
    with pytest.raises(ValueError, match=r"fluid part with regions 'gap2' it must carry zero net flux"):
        solve_buoyant_flow(mesh, **data)


# ---------------------------------------------------------------------------------- 3. the start of Newton

def test_3_an_offset_of_the_temperatures_changes_nothing():
    # walls at 300 K + 1 and 300 K + 0 against 1 and 0: the free temperatures start at the mean prescribed
    # temperature, not at 0 K with a false layer of 300 K at every wall, so the path and the flow are the same
    _m, base = cases.cavity(16, 1e5)
    _m, offset = cases.cavity(16, 1e5, prescribed_temperature={"left": 301.0, "right": 300.0},
                              reference_temperature=300.5)
    assert [s[:2] for s in offset.continuation] == [s[:2] for s in base.continuation]
    du = np.max(np.abs(offset.velocity - base.velocity)) / np.ptp(base.velocity)
    dT = np.max(np.abs(offset.temperature - 300.0 - base.temperature)) / np.ptp(base.temperature)
    print(f"3: path {[s[:2] for s in base.continuation]}; u {du:.1e}, T {dT:.1e}")
    assert max(du, dT) <= 1e-9



# ---------------------------------------------------------------------------------- 2. at rest above onset

BELOW = dict(hot="top", prescribed_temperature={"bottom": 1.0, "top": 0.0})       # heated from below


def _roll(amplitude):
    return lambda x, y: np.stack([0 * x, amplitude * np.cos(np.pi * x) * np.sin(np.pi * y)], axis=-1)


def test_2_a_fluid_heated_from_below_at_rest_above_onset_is_warned_and_the_recipe_reaches_convection():
    _m, rest = cases.cavity(16, 1e4, **BELOW)
    nu_rest = cases.nusselt(rest)[0]
    assert abs(nu_rest - 1) < 1e-6
    assert any(w.startswith("at rest above onset") for w in rest.warnings), rest.warnings
    # the documented recipe: one roll of the buoyancy's size (rho beta dT |g| = Ra Pr = 7.1e3 here), then initial=
    _m, kick = cases.cavity(16, 1e4, body_force_density=_roll(1e4), **BELOW)
    _m, convective = cases.cavity(16, 1e4, initial=kick, **BELOW)
    nu = cases.nusselt(convective)[0]
    print(f"2: Nu at rest {nu_rest:.6f}, after the recipe {nu:.6f}")
    assert nu > 2.0 and not any(w.startswith("at rest above onset") for w in convective.warnings)


def test_2_no_warning_below_onset_or_when_heated_from_above():
    _m, below_onset = cases.cavity(16, 1e3, **BELOW)
    _m, from_above = cases.cavity(16, 1e4, hot="top")
    for result in (below_onset, from_above):
        assert not any(w.startswith("at rest above onset") for w in result.warnings), result.warnings


# ---------------------------------------------------------------------------------- 5. small items

@pytest.mark.parametrize("extra, name", [(dict(inward_heat_flux=5.0), "inward_heat_flux"),
                                          (dict(convection=(1.0, 2.0)), "convection"),
                                          (dict(traction=[(0.0, 0.0)]), "traction")])
def test_5_a_value_in_place_of_a_tag_map_is_a_value_error_naming_it(extra, name):
    with pytest.raises(ValueError, match=rf"{name} must map boundary tags"):
        cases.cavity(8, 1e3, **extra)


@pytest.mark.parametrize("extra, pair", [
    (dict(inward_heat_flux={"left": 1.0}), "prescribed_temperature and inward_heat_flux"),
    (dict(convection={"right": (1.0, 0.0)}), "prescribed_temperature and convection"),
    (dict(traction={"top": (0.0, 0.0)}), "prescribed_velocity and traction")])
def test_5_a_tag_with_two_conditions_is_refused(extra, pair):
    with pytest.raises(ValueError, match=rf"in both {pair}"):
        cases.cavity(8, 1e3, **extra)


def test_5_an_isothermal_fluid_at_rest_converges_at_once():
    # all walls 293.15 K with T_ref 300: the buoyancy is uniform and the pressure holds it; it failed before the
    # conduction start (item 3)
    _m, result = cases.cavity(16, 1e4, prescribed_temperature={"left": 293.15, "right": 293.15},
                              reference_temperature=300.0)
    assert len(result.continuation) == 1 and result.continuation[0][3]
    assert np.abs(result.velocity).max() < 1e-9


def test_5_the_balance_of_an_isothermal_through_flow_is_round_off():
    # the net enthalpy flow is round-off, the gross flow is not: the balance was 1.0 (round-off over round-off)
    result = solve_buoyant_flow(_channel(), prescribed_velocity={"top": (0.0, 0.0), "bottom": (0.0, 0.0),
                                                                 "left": _parabola(1.0)},
                                **{**COMMON, "prescribed_temperature": {"left": 1.0}})
    print(f"5: balance {result.relative_energy_balance:.1e}")
    assert result.relative_energy_balance < 1e-10


@pytest.mark.slow
def test_3_ra_1e7_converges_at_both_temperature_levels_to_the_same_heat_rate():
    # the re-check's case: 24 x 24, dT 20, walls at 310/290 and at +-10. From 0 K or from the conduction solution
    # the 300 K level raised BuoyantFlowConvergenceError; from the mean both levels give the same heat rate
    rates = []
    for low, high in ((290.0, 310.0), (-10.0, 10.0)):
        _m, result = cases.cavity(24, 1e7, prescribed_temperature={"left": high, "right": low},
                                  reference_temperature=0.5 * (low + high),
                                  gravitational_acceleration=(0.0, -1e7 * cases.PR / (cases.BETA * (high - low))))
        rates.append(cases.nusselt(result)[0])
    print(f"3: Ra 1e7 heat rate at 310/290 {rates[0]:.10f}, at +-10 {rates[1]:.10f}")
    assert abs(rates[0] - rates[1]) <= 1e-9 * rates[1]


def _air_square(prescribed_temperature, reference_temperature, convection=None):
    """An air square, 20 mm, 8 x 8, all walls no slip (SI)."""
    mesh = cases.square(8, width=0.02, height=0.02)
    return solve_buoyant_flow(mesh, fluid_regions=("fluid",), mass_density={"fluid": 1.2},
                              dynamic_viscosity={"fluid": 1.8e-5}, isobaric_expansion_coefficient={"fluid": 1 / 300},
                              thermal_conductivity={"fluid": 0.026}, volumetric_heat_capacity={"fluid": 1200.0},
                              reference_temperature=reference_temperature, gravitational_acceleration=(0.0, -9.81),
                              prescribed_velocity={t: (0.0, 0.0) for t in ("left", "right", "top", "bottom")},
                              prescribed_temperature=prescribed_temperature, convection=convection)


@pytest.mark.parametrize("difference, bound", [(1e-4, 1e-8), (1e-6, 1e-6)])
def test_review_a_small_difference_at_a_kelvin_level_converges_to_the_case_at_zero(difference, bound):
    # 300 K + 1e-4 K against 300 K stopped at 1/128 g: the heat rows were scaled by |T - 300| while their rounding is
    # eps 300 (and the buoyancy's by eps T). With the rounding floor it converges; against the same case at 0 K, u
    # and T - 300 agree to 2.7e-10, 5.1e-10 (1e-4 K) and 4.8e-8, 3.0e-8 (1e-6 K): the resolution of T at 300 K is
    # eps 300 = 6.7e-14 K (measured; the bounds are post hoc)
    hot = _air_square({"left": 300.0 + difference, "right": 300.0}, 300.0)
    zero = _air_square({"left": difference, "right": 0.0}, 0.0)
    assert len(hot.continuation) == 1 and hot.continuation[0][3]
    du = np.abs(hot.velocity - zero.velocity).max() / np.abs(zero.velocity).max()
    dt = np.abs((hot.temperature - 300.0) - zero.temperature).max() / difference
    print(f"review: {difference:g} K at 300 K against 0 K: u {du:.1e}, T {dt:.1e}")
    assert du <= bound and dt <= bound


def test_review_an_isothermal_room_at_a_kelvin_level_is_at_rest_at_once():
    result = _air_square({t: 310.0 for t in ("left", "right", "top", "bottom")}, 300.0)
    assert len(result.continuation) == 1 and result.continuation[0][1] <= 1 and result.continuation[0][3]
    assert np.abs(result.velocity).max() < 1e-12


def test_review_a_wall_and_a_convection_at_one_temperature_level_are_at_rest_at_once():
    # one wall at 293.15 K, the other convecting to 293.15 K: the residual was 1.0 (rounding over rounding)
    result = _air_square({"left": 293.15}, 293.15, convection={"right": (10.0, 293.15)})
    assert len(result.continuation) == 1 and result.continuation[0][3]
    assert np.abs(result.velocity).max() < 1e-12 and np.ptp(result.temperature) < 1e-10


def test_review_a_convection_only_case_is_the_same_at_300_k_and_its_balance_is_round_off():
    # convection only, 310 against 290 K: the heat rows were measured from 0 K (no prescribed temperature), so the
    # two levels agreed to 1.2e-8 (2.4e-12 at +-10 K), and the balance read 1.0: the net convective heat is
    # round-off, the gross is not. Measured now: u 1.2e-15, T 3.7e-15 of its range; balance 1.6e-15 (bounds post hoc)
    level = {shift: _air_square({}, shift, convection={"left": (10.0, shift + 10.0), "right": (10.0, shift - 10.0)})
             for shift in (0.0, 300.0)}
    a, b = level[0.0], level[300.0]
    du = np.abs(a.velocity - b.velocity).max() / np.abs(a.velocity).max()
    dt = np.abs(a.temperature - (b.temperature - 300.0)).max() / np.ptp(a.temperature)
    print(f"review: convection only, 0 K against 300 K: u {du:.1e}, T {dt:.1e}, balance {b.relative_energy_balance:.1e}")
    assert du <= 1e-12 and dt <= 1e-12
    assert a.relative_energy_balance <= 1e-12 and b.relative_energy_balance <= 1e-12


def test_review_a_newton_stalled_at_rounding_says_rounding(monkeypatch):
    # with the floor taken away, 1e-6 K at 300 K stalls again; the error then names the cause
    import galerkin._rounding_floor as floor
    from galerkin.buoyant_flow import BuoyantFlowConvergenceError
    monkeypatch.setattr(floor, "FACTOR", 0.0)
    with pytest.raises(BuoyantFlowConvergenceError, match="rounding level of its terms"):
        _air_square({"left": 300.000001, "right": 300.0}, 300.0)


def _strong_air_square(level, difference, rayleigh=1e5):
    """The air square at ``level`` K with ``difference`` K between left and right, gravity scaled to ``rayleigh``."""
    g = rayleigh * (1.8e-5 / 1.2) * (0.026 / 1200) / ((1 / 300) * difference * 0.02 ** 3)
    mesh = cases.square(8, width=0.02, height=0.02)
    return solve_buoyant_flow(mesh, fluid_regions=("fluid",), mass_density={"fluid": 1.2},
                              dynamic_viscosity={"fluid": 1.8e-5}, isobaric_expansion_coefficient={"fluid": 1 / 300},
                              thermal_conductivity={"fluid": 0.026}, volumetric_heat_capacity={"fluid": 1200.0},
                              reference_temperature=level, gravitational_acceleration=(0.0, -g),
                              prescribed_velocity={t: (0.0, 0.0) for t in ("left", "right", "top", "bottom")},
                              prescribed_temperature={"left": level + difference, "right": level})


def test_review_a_difference_below_the_rounding_of_its_level_is_warned():
    # Ra 1e5 at 300 K: against the same case at 0 K the velocity is off by 2.1e-7 at 1e-7 K, 2.0e-6 at 1e-8 K and
    # 2.4e-5 at 1e-9 K (2.2e-6, 1.1e-3 and 5.2e-2 while the floor could end a falling iteration), which was silent.
    # Warned once the floor exceeds 1e6 times the heat rows' own scale (from about 1e-7 K at 300 K); 1e-4 and 1e-6 K
    # stay quiet, and so does an isothermal room. The error's lower bound (1e-6, it was 1e-4 for the error of the
    # earlier stopping rule) says only that the warned case is off by more than rounding; it is post hoc
    def codes(result):
        return [w.split(":")[0] for w in result.warnings]
    loud = _strong_air_square(300.0, 1e-8)
    quiet = _strong_air_square(0.0, 1e-8)
    error = np.abs(loud.velocity - quiet.velocity).max() / np.abs(quiet.velocity).max()
    print(f"review: 1e-8 K at 300 K, Ra 1e5: velocity off by {error:.1e}; warnings {codes(loud)}")
    assert "rounding limits the resolution" in codes(loud) and error > 1e-6
    assert "rounding limits the resolution" not in codes(quiet)
    for difference in (1e-4, 1e-6):
        assert "rounding limits the resolution" not in codes(_strong_air_square(300.0, difference))
    room = _air_square({t: 310.0 for t in ("left", "right", "top", "bottom")}, 300.0)
    assert "rounding limits the resolution" not in codes(room)


def test_review_a_the_floor_never_ends_a_falling_iteration():
    # Ra 1e5 at 300 K with 1e-6 K between the walls: the floored norm reached 1e-10 while Newton was still falling
    # fast in the rows' own scale, and it stopped there; the velocity was 2.1e-6 off the same case at 0 K. The floor
    # now accepts only a stalled iteration (galerkin._rounding_floor.rounding_stop): 2.3e-8, and the result says it
    # stopped at rounding. The bound 1e-7 is post hoc; the same case at 0 K converges in its own scale
    loud, quiet = _strong_air_square(300.0, 1e-6), _strong_air_square(0.0, 1e-6)
    error = np.abs(loud.velocity - quiet.velocity).max() / np.abs(quiet.velocity).max()
    print(f"review: 1e-6 K at 300 K, Ra 1e5: velocity off by {error:.1e}, {loud.continuation[-1][1]} iterations")
    assert error <= 1e-7 and loud.stopped_at_rounding and not quiet.stopped_at_rounding


def test_review_a_a_slow_phase_above_rounding_is_not_a_rounding_stop():
    # Ra 1e5 at 300 K with 1e-10 K between the walls: after a slow early phase the own-scale residual fell by less
    # than half in an iteration while the floored norm was at 1e-10, at 54 eps of the momentum terms (the floor admits
    # 100); that read as stalled and Newton stopped, the velocity 0.24 off the same case at 0 K. A rounding stop now
    # needs the residual within STOP_NOISE (1) eps of its terms; the stalled residual there is 0.15. Within
    # 2 eps T0 / dT (2.7e-4 against 6.7e-4; the factor 2 is post hoc), and the warning states that resolution
    loud, quiet = _strong_air_square(300.0, 1e-10), _strong_air_square(0.0, 1e-10)
    error = np.abs(loud.velocity - quiet.velocity).max() / np.abs(quiet.velocity).max()
    resolved = np.finfo(float).eps * 300.0 / 1e-10
    print(f"review: 1e-10 K at 300 K, Ra 1e5: velocity off by {error:.1e} (eps T0 / dT {resolved:.1e}), "
          f"{loud.continuation[-1][1]} iterations")
    assert error <= 2 * resolved and loud.stopped_at_rounding
    assert any(w.startswith("rounding limits the resolution") and "wrong by at least about eps T0 / dT" in w
               for w in loud.warnings)


def test_review_a_a_stop_above_the_rounding_of_its_terms_says_how_far(monkeypatch):
    # 3e-12 K at 300 K is about 50 roundings of the level, so rounding decides where Newton stops, and that differs with
    # the processor's BLAS kernel. SkylakeX: at 0.73 to 0.97 eps of its terms, above their rounding (0.1-0.25), the velocity
    # 0.10 to 0.15 off the 0 K case, against eps T0 / dT = 2.2e-2 (with STOP_NOISE 4: 2.2 eps, 0.29 off). Haswell and Zen:
    # at the rounding itself, 0.030 off. The warning states the case that occurred: "at least about" STOP_ERROR x
    # eps T0 / dT (0.21 at 0.97), which here covers the error, or the resolution, within the factor 2 of the test above
    from galerkin import buoyant_flow
    from galerkin._rounding_floor import STOP_ERROR, STOP_REPORTED
    calls, warn = [], buoyant_flow._warnings
    monkeypatch.setattr(buoyant_flow, "_warnings", lambda *args: calls.append(args) or warn(*args))
    loud = _strong_air_square(300.0, 3e-12)
    (arguments,) = calls
    quiet = _strong_air_square(0.0, 3e-12)
    error = np.abs(loud.velocity - quiet.velocity).max() / np.abs(quiet.velocity).max()
    resolved = np.finfo(float).eps * 300.0 / 3e-12

    def rounding(warnings):
        (text,) = [w for w in warnings if w.startswith("rounding limits the resolution")]
        return text

    def stated(text):
        return float(text.split("wrong by at least about ")[1].split(" ")[0])
    text, multiple = rounding(loud.warnings), arguments[0].stop_rounding_multiple
    print(f"review: 3e-12 K at 300 K, Ra 1e5: stopped at {multiple:.2g} eps, velocity off by {error:.1e}; {text}")
    assert loud.stopped_at_rounding
    if multiple > STOP_REPORTED:
        assert "Newton stopped with its residual at" in text and stated(text) >= error
    else:
        assert "wrong by at least about eps T0 / dT" in text and error <= 2 * resolved
    # the same solution as if stopped at 0.97 eps: the message on every processor
    arguments[0].stop_rounding_multiple = 0.97
    text = rounding(warn(*arguments)[0])
    assert "Newton stopped with its residual at 0.97 eps of its terms, above their rounding" in text
    assert stated(text) == pytest.approx(STOP_ERROR * 0.97 * resolved, rel=0.05)


# textbook values near 300 K (water: Incropera, Table A.6; unused engine oil: Table A.5): rho, mu, k, rho_c, beta
FLUIDS = {"water": (997.0, 8.55e-4, 0.613, 4.17e6, 2.76e-4), "oil": (884.0, 0.486, 0.145, 1.688e6, 7.0e-4),
          "air": (1.2, 1.8e-5, 0.026, 1200.0, 1 / 300)}


def _heated_square(fluid, heat, rayleigh, difference, level, **extra):
    """A 20 mm square of ``fluid`` (8 x 8), the right wall at ``level`` K and the left one either ``difference`` K
    warmer ("side") or taking in the flux k difference / L ("flux"), gravity scaled to ``rayleigh`` on that
    difference."""
    rho, mu, k, rho_c, beta = FLUIDS[fluid]
    g = rayleigh * (mu / rho) * (k / rho_c) / (beta * difference * 0.02 ** 3)
    heating = (dict(prescribed_temperature={"left": level + difference, "right": level}) if heat == "side" else
               dict(prescribed_temperature={"right": level}, inward_heat_flux={"left": k * difference / 0.02}))
    return solve_buoyant_flow(cases.square(8, width=0.02, height=0.02), fluid_regions=("fluid",),
                              mass_density={"fluid": rho}, dynamic_viscosity={"fluid": mu},
                              isobaric_expansion_coefficient={"fluid": beta}, thermal_conductivity={"fluid": k},
                              volumetric_heat_capacity={"fluid": rho_c}, reference_temperature=level,
                              gravitational_acceleration=(0.0, -g),
                              prescribed_velocity={t: (0.0, 0.0) for t in ("left", "right", "top", "bottom")},
                              **heating, **extra)


@pytest.mark.parametrize("fluid, heat, rayleigh, difference, iterations, before", [
    ("oil", "flux", 1e5, 1e-10, 4, 0.88), ("water", "flux", 1e3, 1e-10, 2, 2.1e-2),
    ("water", "side", 1e3, 1e-6, 3, 7.2e-6), ("air", "flux", 1e5, 1e-8, 8, 5.1e-4)])
def test_review_a_iterations_used_up_are_no_rounding_stop_while_still_falling(fluid, heat, rayleigh, difference,
                                                                             iterations, before):
    # newton_iterations used up (continuation_steps=1): "no iteration left" made the state a rounding stop whatever
    # its own residual still did, and it was accepted ``before`` off the same case at 0 K (5 x max(eps T0 / dT, 1e-9)
    # is the limit; the water case without a warning). The last state now needs the same stall as any other rounding
    # stop, else the solve is refused as unconverged; the next iteration or two converge
    from galerkin.buoyant_flow import BuoyantFlowConvergenceError
    quiet = _heated_square(fluid, heat, rayleigh, difference, 0.0)
    limit = 5 * max(np.finfo(float).eps * 300.0 / difference, 1e-9)
    try:
        loud = _heated_square(fluid, heat, rayleigh, difference, 300.0, newton_iterations=iterations,
                              continuation_steps=1)
    except BuoyantFlowConvergenceError:
        return
    error = np.abs(loud.velocity - quiet.velocity).max() / np.abs(quiet.velocity).max()
    print(f"review: {fluid} {heat} Ra {rayleigh:g} {difference:g} K, {iterations} iterations: off by {error:.1e} "
          f"(was {before:.1e})")
    assert error <= limit


def test_review_a_a_slow_phase_at_a_few_eps_is_no_rounding_stop():
    # oil heated by a wall flux, Ra 1e5, 1e-10 K: the own residual fell by 0.64 at 3.9 eps of its terms, within the
    # earlier STOP_NOISE (4) though the stalled residual there is 0.17-0.21; it stopped after 5 iterations 0.23 off
    # the 0 K case (4.4e-4 run on). With STOP_NOISE 1 it stops after 7, 2.0e-3 off, within 5 eps T0 / dT (3.3e-3; post
    # hoc), and the warning's "at least about" 1.5e-3 is within 1.3 of it
    loud, quiet = _heated_square("oil", "flux", 1e5, 1e-10, 300.0), _heated_square("oil", "flux", 1e5, 1e-10, 0.0)
    error = np.abs(loud.velocity - quiet.velocity).max() / np.abs(quiet.velocity).max()
    print(f"review: oil, flux, Ra 1e5, 1e-10 K: off by {error:.1e} after {loud.continuation[-1][1]} iterations")
    assert error <= 5 * np.finfo(float).eps * 300.0 / 1e-10 and loud.stopped_at_rounding
