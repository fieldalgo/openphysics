# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A time-dependent ambient temperature of surface radiation in transient 2D and 3D heat.

The registered cases (docs/packages/galerkin/thermal_radiation.md), sampled at the end of every
backward-Euler step:

- A1 a manufactured lumped history T(t) = 600 + 150 sin(2 pi t / 600 s) of a 1 cm square (2D) and
  cube (3D), k = 1e6 W/(m K) (Biot <= 2.2e-7), driven by the ambient
  Ta(t) = (T^4 + rho c (V/A) T' / (eps sigma))^(1/4) (> 0: min of Ta^4 is 4.05e10 K^4 in 2D,
  4.08e10 in 3D): first order in time (>= 0.9), finest largest error <= 2e-3 of the swing 2 dT,
  first-order Richardson of the history <= 2e-4;
- A2 a step of the ambient at a grid time equals the two runs joined at that time (restart from
  the state there) to 1e-8 of the largest temperature (the Newton acceptance; the restart's
  reference temperatures differ);
- A3 a constant callback(time) gives the scalar's solve bit for bit;
- A4 every step's heat balance <= 1e-10 and quadratic Newton;
- A5 a thermal cycle of the surroundings: a 3D box slab equals the 2D slab (gap order >= 1.8,
  <= 2e-3 of the swing at nx = 64);
- A7 the named refusals.
"""
import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA

from galerkin.mesh import rectangle_mesh
from galerkin.mesh3d import box_mesh
from galerkin.thermal import solve_steady_heat
from galerkin.thermal3d import solve_steady_heat_3d
from galerkin.transient_heat import TransientHeatStepError, solve_transient_heat
from galerkin.transient_heat3d import solve_transient_heat_3d
from test_thermal_radiation import QUADRATIC, _orders, _quadratic

CONVERGENCE_ERROR = 2e-3
RICHARDSON = 2e-4
BALANCE = 1e-10
NEWTON_ACCEPTANCE = 1e-8

LUMP = dict(side=0.01, k=1e6, rc=1e5, eps=0.9, T0=600.0, dT=150.0, period=600.0)
OMEGA = 2 * np.pi / LUMP["period"]


def _exact(t):
    return LUMP["T0"] + LUMP["dT"] * np.sin(OMEGA * t)


def _ambient(volume_per_area):
    c = LUMP["rc"] * volume_per_area / (LUMP["eps"] * SIGMA)
    return lambda t: float((_exact(t) ** 4 + c * LUMP["dT"] * OMEGA * np.cos(OMEGA * t)) ** 0.25)


def _lumped(dim, steps):
    s = LUMP
    times = np.linspace(0.0, s["period"], steps + 1)
    if dim == 2:
        mesh = rectangle_mesh(s["side"], s["side"], 2, 2)
        result = solve_transient_heat(mesh, thermal_conductivity=s["k"], volumetric_heat_capacity=s["rc"],
                                      time=times, initial_temperature=np.full(mesh.num_nodes, s["T0"]),
                                      prescribed_temperature={},
                                      radiation={tag: (s["eps"], _ambient(s["side"] / 4)) for tag in mesh.boundary_edges})
    else:
        mesh = box_mesh(s["side"], s["side"], s["side"], 2, 2, 2)
        result = solve_transient_heat_3d(mesh, thermal_conductivity=s["k"], volumetric_heat_capacity=s["rc"],
                                         time=times, initial_temperature=np.full(mesh.num_nodes, s["T0"]),
                                         radiation={tag: (s["eps"], _ambient(s["side"] / 6))
                                                    for tag in mesh.tagged_faces})
    return times, result


def _balance_2d(result):
    terms = (result.generated_heat_rate_per_depth[1:], result.reaction_heat_rate_per_depth,
             -(result.outward_prescribed_heat_rate_per_depth if result.outward_prescribed_heat_rate_per_depth
               is not None else 0 * result.reaction_heat_rate_per_depth),
             -(result.outward_convective_heat_rate_per_depth if result.outward_convective_heat_rate_per_depth
               is not None else 0 * result.reaction_heat_rate_per_depth),
             -result.outward_radiative_heat_rate_per_depth, -result.heat_storage_rate_per_depth)
    return float(np.max(abs(sum(t.sum(axis=1) for t in terms)) / sum(abs(t).sum(axis=1) for t in terms)))


def _balance_3d(result):
    terms = (result.generated_heat_rate, result.reaction_heat_rate, -result.outward_prescribed_heat_rate,
             -result.outward_convective_heat_rate, -result.outward_radiative_heat_rate, -result.heat_storage_rate)
    return float(np.max(abs(sum(t.sum(axis=1) for t in terms)) / sum(abs(t).sum(axis=1) for t in terms)))


@pytest.mark.parametrize("dim", [2, 3])
def test_a1_manufactured_lumped_history_is_first_order(dim):
    swing = 2 * LUMP["dT"]
    errors = []
    for steps in (100, 200, 400, 800):
        times, result = _lumped(dim, steps)
        assert (_balance_2d if dim == 2 else _balance_3d)(result) <= BALANCE
        errors.append(result.temperature.mean(axis=1) - _exact(times))
    largest = [float(np.max(abs(e))) for e in errors]
    assert min(_orders(largest)) >= 0.9, largest
    assert largest[-1] / swing <= CONVERGENCE_ERROR, largest
    assert np.max(abs(2 * errors[-1][::2] - errors[-2])) / swing <= RICHARDSON


def _step_2d(times, initial, ambient):
    mesh = rectangle_mesh(0.02, 0.01, 4, 2)
    return mesh, solve_transient_heat(
        mesh, thermal_conductivity=5.0, volumetric_heat_capacity=1e6, time=times, initial_temperature=initial,
        prescribed_temperature={int(i): 700.0 for i in np.unique(mesh.boundary["left"])},
        convection={"top": (10.0, 290.0)}, radiation={"right": (0.8, ambient)})


def _step_3d(times, initial, ambient):
    mesh = box_mesh(0.02, 0.01, 0.01, 4, 2, 2)
    return mesh, solve_transient_heat_3d(
        mesh, thermal_conductivity=5.0, volumetric_heat_capacity=1e6, time=times, initial_temperature=initial,
        prescribed_temperature={int(i): 700.0 for i in np.unique(mesh.tagged_faces["x0"])},
        convection={"z1": (10.0, 290.0)}, radiation={"x1": (0.8, ambient)})


@pytest.mark.parametrize("solve", [_step_2d, _step_3d])
def test_a2_a_step_equals_the_restarted_runs(solve):
    times = np.linspace(0.0, 120.0, 41)
    switch = times[20]
    nodes = (rectangle_mesh(0.02, 0.01, 4, 2) if solve is _step_2d else box_mesh(0.02, 0.01, 0.01, 4, 2, 2)).num_nodes
    initial = np.full(nodes, 700.0)
    _, one = solve(times, initial, lambda t: 300.0 if t <= switch else 500.0)
    _, first = solve(times[:21], initial, 300.0)
    _, second = solve(times[20:], first.temperature[-1], 500.0)
    joined = np.vstack([first.temperature, second.temperature[1:]])
    assert np.max(abs(one.temperature - joined)) / np.max(abs(one.temperature)) <= NEWTON_ACCEPTANCE


@pytest.mark.parametrize("solve", [_step_2d, _step_3d])
def test_a3_constant_callback_is_the_scalar(solve):
    times = np.linspace(0.0, 60.0, 7)
    nodes = (rectangle_mesh(0.02, 0.01, 4, 2) if solve is _step_2d else box_mesh(0.02, 0.01, 0.01, 4, 2, 2)).num_nodes
    _, scalar = solve(times, np.full(nodes, 700.0), 350.0)
    _, callback = solve(times, np.full(nodes, 700.0), lambda t: 350.0)
    for name in scalar.__dataclass_fields__:
        a, b = getattr(scalar, name), getattr(callback, name)
        if isinstance(a, np.ndarray):
            assert np.array_equal(a, b), name
        else:
            assert a == b, name


SLAB = dict(L=0.1, W=0.02, k=2.0, rc=2e6, T_fixed=600.0, eps=0.8, h=10.0, T_conv=290.0)


def _cycle(t):
    return 400.0 + 100.0 * np.sin(2 * np.pi * t / 2000.0)


def test_a5_thermal_cycle_box_slab_equals_the_2d_slab():
    s = SLAB
    times = np.linspace(0.0, 4000.0, 81)
    gaps, ratios = [], []
    for nx in (8, 16, 32, 64):
        mesh3 = box_mesh(s["L"], s["W"], s["W"], nx, 2, 2)
        ours = solve_transient_heat_3d(
            mesh3, thermal_conductivity=s["k"], volumetric_heat_capacity=s["rc"], time=times,
            initial_temperature=np.full(mesh3.num_nodes, s["T_fixed"]),
            prescribed_temperature={int(i): s["T_fixed"] for i in np.unique(mesh3.tagged_faces["x0"])},
            convection={"x1": (s["h"], s["T_conv"])}, radiation={"x1": (s["eps"], _cycle)})
        mesh2 = rectangle_mesh(s["L"], s["W"], nx, 2)
        plane = solve_transient_heat(
            mesh2, thermal_conductivity=s["k"], volumetric_heat_capacity=s["rc"], time=times,
            initial_temperature=np.full(mesh2.num_nodes, s["T_fixed"]),
            prescribed_temperature={int(i): s["T_fixed"] for i in np.unique(mesh2.boundary["left"])},
            convection={"right": (s["h"], s["T_conv"])}, radiation={"right": (s["eps"], _cycle)})
        assert _balance_3d(ours) <= BALANCE and _balance_2d(plane) <= BALANCE
        surface3 = ours.temperature[:, np.unique(mesh3.tagged_faces["x1"])].mean(axis=1)
        surface2 = plane.temperature[:, np.unique(mesh2.boundary["right"])].mean(axis=1)
        gaps.append(float(np.max(abs(surface3 - surface2)) / np.ptp(surface2)))
        ratios += [r for history in ours.newton_residuals for r in _quadratic(history)]
    assert min(_orders(gaps)) >= 1.8, gaps
    assert gaps[-1] <= CONVERGENCE_ERROR, gaps
    assert ratios and min(ratios) >= QUADRATIC


def test_a7_refusals():
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    box = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    held = {int(i): 500.0 for i in np.unique(mesh.boundary["left"])}
    held3 = {int(i): 500.0 for i in np.unique(box.tagged_faces["x0"])}

    def transient(radiation):
        return solve_transient_heat(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0, time=[0.0, 1.0, 2.0],
                                    initial_temperature=np.full(mesh.num_nodes, 500.0), prescribed_temperature=held,
                                    radiation=radiation)

    def transient3(radiation):
        return solve_transient_heat_3d(box, thermal_conductivity=1.0, volumetric_heat_capacity=1.0,
                                       time=[0.0, 1.0, 2.0], initial_temperature=np.full(box.num_nodes, 500.0),
                                       prescribed_temperature=held3, radiation=radiation)
    for bad, words in ((lambda t: 0.0, "absolute temperature > 0 K"), (lambda t: -5.0, "absolute temperature > 0 K"),
                       (lambda t: np.nan, "finite"), (lambda t: np.inf, "finite")):
        with pytest.raises(TransientHeatStepError) as info:
            transient({"right": (0.5, bad)})
        assert words in str(info.value.__cause__)
        with pytest.raises(ValueError, match=words):
            transient3({"x1": (0.5, bad)})
    with pytest.raises(TransientHeatStepError) as info:                 # positive at t0, then zero
        transient({"right": (0.5, lambda t: 300.0 if t < 1.5 else 0.0)})
    assert info.value.time_index == 2 and "> 0 K" in str(info.value.__cause__)
    with pytest.raises(TransientHeatStepError) as info:
        transient({"right": (lambda t: 0.5, 300.0)})
    assert "emissivity must not depend on time" in str(info.value.__cause__)
    with pytest.raises(TransientHeatStepError) as info:
        transient({"right": (0.5, lambda p, n, t: np.full(3, 300.0))})
    assert "exactly shape" in str(info.value.__cause__)
    with pytest.raises(TransientHeatStepError) as info:
        transient({"right": (0.5, lambda a, b, c, d: 300.0)})
    assert "must take exactly one of the forms" in str(info.value.__cause__)
    with pytest.raises(ValueError, match="emissivity must be a constant"):
        transient3({"x1": (lambda t: 0.5, 300.0)})
    with pytest.raises(ValueError, match="callback\\(time\\) -> scalar"):
        transient3({"x1": (0.5, lambda p, n: 300.0)})
    with pytest.raises(ValueError, match="finite real scalar"):
        transient3({"x1": (0.5, lambda t: np.array([300.0, 300.0]))})
    with pytest.raises(TypeError, match="SI numbers only"):
        transient3({"x1": (0.5, "300 K")})
    with pytest.raises(ValueError, match="depends on time, which a steady solve has not"):
        solve_steady_heat(mesh, thermal_conductivity=1.0, prescribed_temperature=held,
                          radiation={"right": (0.5, lambda t: 300.0)})
    with pytest.raises(ValueError, match="taken by solve_transient_heat_3d only"):
        solve_steady_heat_3d(box, thermal_conductivity=1.0, prescribed_temperature=held3,
                             radiation={"x1": (0.5, lambda t: 300.0)})
