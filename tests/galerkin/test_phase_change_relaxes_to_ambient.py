# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A body cooled to its ambient by convection, far from its melting range, is not refused by the phase-change solve.

With a small h L/k the step's rows round at eps k |T - T_s| per edge (the Kirchhoff variable counts from the
solidus), above a uniform error's part of each row, while the edge terms cancel exactly in the summed balance: the
Newton iteration stopped at its rounding floor with an imbalance equal to the whole throughput, after some 47 to 60
time constants. The step now shifts every free node by one temperature, found by a secant, so that the sum balances
(galerkin._heat_balance.level_shift). The shift is refused unless the imbalance equals the sum of the free rows (else
heat is lost outside the rows, and a shift would hide it: review finding, a leak in the conduction was accepted), and
kept only if the shifted rows still round at their floor.

The 3D solve (galerkin.phase_change3d) shares the region solve's step and stopped the same way (lumped mass; it refuses
consistent mass with latent heat): steel, copper and silicon cubes at 48 to 63 time constants.

Held-out cases (stated before they were run): brass, titanium with consistent mass and the region solve with an inert
half of another conductivity run through. Steel with a side held at the ambient did not, nor three held-side cases
stated after it (a limit on the page: with a held side the throughput is itself the rounding of the enthalpies).
"""
import numpy as np
import pytest

from galerkin import phase_change
from galerkin.mesh import rectangle_mesh
from galerkin.phase_change import PhaseChangeConvergenceError, solve_phase_change_heat

TA = 293.15
SIDES = ("left", "right", "top", "bottom")
#: side m, k W/(m K), h W/(m^2 K), start above the ambient K, rho c J/(m^3 K)
BODIES = {"steel": (0.1, 45.0, 10.0, 50.0, 3.6e6), "copper 5 mm": (0.005, 400.0, 5.0, 80.0, 3.45e6),
          "silicon 0.5 mm": (5e-4, 150.0, 10.0, 100.0, 1.6e6)}
LONG = {"aluminium": (0.02, 237.0, 10.0, 50.0, 2.4e6), "casting": (0.1, 30.0, 50.0, 400.0, 3.9e6)}
HELD_OUT = {"brass": ((0.03, 110.0, 20.0, 60.0, 3.2e6), 8, True), "titanium": ((0.05, 7.0, 15.0, 100.0, 2.4e6), 16, False)}


def cooled(body, lumped=True, spans=60, steps=101, cells=8, held_left=False, held_bottom=False):
    side, k, h, rise, rc = body
    m = rectangle_mesh(side, side, cells, cells)
    span = spans * rc * side / (4 * h)
    start = np.full(m.num_nodes, TA + rise)
    held = {}
    if held_left or held_bottom:
        held = {int(i): TA for i in np.flatnonzero(np.isclose(m.nodes[:, 0 if held_left else 1], 0.0))}
        start[list(held)] = TA
    sides = tuple(t for t in SIDES if not (held_left and t == "left") and not (held_bottom and t == "bottom"))
    return solve_phase_change_heat(m, thermal_conductivity=k, volumetric_heat_capacity=rc, volumetric_latent_heat=1.8e9,
                                   solidus_temperature=1300.0, liquidus_temperature=1360.0,
                                   time=np.linspace(0.0, span, steps), initial_temperature=start,
                                   prescribed_temperature=held, convection={t: (h, TA) for t in sides}, lumped_mass=lumped)


@pytest.mark.parametrize("lumped", [True, False])
@pytest.mark.parametrize("name", sorted(BODIES))
def test_a_body_cooled_to_its_ambient_runs_through(name, lumped):
    result = cooled(BODIES[name], lumped)
    assert np.max(np.abs(np.asarray(result.temperature)[-1] - TA)) < 1e-8


@pytest.mark.parametrize("name", sorted(LONG))
def test_bodies_over_200_time_constants(name):
    result = cooled(LONG[name], spans=200, steps=201)
    assert np.max(np.abs(np.asarray(result.temperature)[-1] - TA)) < 1e-8


def test_a_balance_the_shift_cannot_meet_is_still_refused(monkeypatch):
    # Injection: a balance rule that only an exact zero meets. The shift cannot give it, and the step is refused in
    # its own words, not accepted by the shift.
    monkeypatch.setattr(phase_change, "_balance_kept", lambda imbalance, *rest: imbalance == 0.0)
    with pytest.raises(PhaseChangeConvergenceError, match="heat balance"):
        cooled(BODIES["steel"])


@pytest.mark.parametrize("name", sorted(BODIES)[:2])
def test_the_region_solve_runs_through_too(name):
    from galerkin.mesh import Mesh
    from galerkin.phase_change import solve_phase_change_heat_regions
    side, k, h, rise, rc = BODIES[name]
    base = rectangle_mesh(side, side, 8, 8)
    cells = np.asarray(base.triangles)
    right = (np.asarray(base.nodes)[cells].mean(axis=1)[:, 0] > side / 2).astype(int)
    mesh = Mesh(base.nodes, cells, regions=right, region_names=["inert", "melts"], boundary=base.boundary,
                boundary_edges=base.boundary_edges)
    materials = {"inert": dict(thermal_conductivity=k, volumetric_heat_capacity=rc),
                 "melts": dict(thermal_conductivity=k, volumetric_heat_capacity=rc, solidus_temperature=1300.0,
                               liquidus_temperature=1360.0, volumetric_latent_heat=1.8e9)}
    span = 60 * rc * side / (4 * h)
    result = solve_phase_change_heat_regions(mesh, regions=materials, time=np.linspace(0.0, span, 101),
                                             initial_temperature=np.full(mesh.num_nodes, TA + rise),
                                             prescribed_temperature={}, convection={t: (h, TA) for t in SIDES})
    assert np.max(np.abs(np.asarray(result.temperature)[-1] - TA)) < 1e-8



@pytest.mark.parametrize("name", sorted(HELD_OUT))
def test_held_out_bodies_run_through(name):
    body, cells, lumped = HELD_OUT[name]
    result = cooled(body, lumped=lumped, cells=cells)
    assert np.max(np.abs(np.asarray(result.temperature)[-1] - TA)) < 1e-8


def test_a_side_held_at_the_ambient_is_still_refused():
    # Held-out case 3, not met (a limit on the page): with a side held at the ambient the throughput is itself the
    # rounding of the enthalpies (they count from the solidus), the move the sum needs (about 2e-13 K) is below their
    # resolution, and the step is refused at time index 10 as it was before the shift.
    with pytest.raises(PhaseChangeConvergenceError, match="time index 10"):
        cooled(BODIES["steel"], held_left=True)


def _region_body(k_inert=45.0, k_melts=200.0, rc_melts=3.0e6, spans=60, steps=101, held_left=False):
    from galerkin.mesh import Mesh
    from galerkin.phase_change import solve_phase_change_heat_regions
    side, h, rise, rc = 0.005, 5.0, 80.0, 3.45e6
    base = rectangle_mesh(side, side, 8, 8)
    cells = np.asarray(base.triangles)
    right = (np.asarray(base.nodes)[cells].mean(axis=1)[:, 0] > side / 2).astype(int)
    mesh = Mesh(base.nodes, cells, regions=right, region_names=["inert", "melts"], boundary=base.boundary,
                boundary_edges=base.boundary_edges)
    materials = {"inert": dict(thermal_conductivity=k_inert, volumetric_heat_capacity=rc),
                 "melts": dict(thermal_conductivity=k_melts, volumetric_heat_capacity=rc_melts, solidus_temperature=1300.0,
                               liquidus_temperature=1360.0, volumetric_latent_heat=1.8e9)}
    span = spans * rc * side / (4 * h)
    start, held = np.full(mesh.num_nodes, TA + rise), {}
    if held_left:
        held = {int(i): TA for i in np.flatnonzero(np.isclose(mesh.nodes[:, 0], 0.0))}
        start[list(held)] = TA
    sides = SIDES[1:] if held_left else SIDES
    return solve_phase_change_heat_regions(mesh, regions=materials, time=np.linspace(0.0, span, steps),
                                           initial_temperature=start, prescribed_temperature=held,
                                           convection={t: (h, TA) for t in sides})


def test_held_out_the_region_solve_with_an_interface_of_two_conductivities():
    result = _region_body()
    assert np.max(np.abs(np.asarray(result.temperature)[-1] - TA)) < 1e-8


def _leaking(conduction, leak):
    def leaky(edges, u, n):
        r = conduction(edges, u, n)
        return r + leak * float(np.sum(np.abs(r))) / n
    return leaky


@pytest.mark.parametrize("name, leak", [("steel", 1e-7), ("copper 5 mm", 1e-6)])
def test_a_leak_in_the_conduction_is_refused_while_heat_flows(monkeypatch, name, leak):
    # Injection (review): conduction no longer sums to zero, so heat is lost outside the rows. The shift must not
    # cover it. 20 steps to 3 time constants: heat flows.
    monkeypatch.setattr(phase_change, "_edge_conduction", _leaking(phase_change._edge_conduction, leak))
    with pytest.raises(PhaseChangeConvergenceError):
        cooled(BODIES[name], spans=3, steps=21)


def test_a_leak_in_the_region_solve_is_refused_while_heat_flows(monkeypatch):
    from galerkin import _phase_change_regions as regions
    monkeypatch.setattr(regions, "edge_conduction", _leaking(regions.edge_conduction, 1e-6))
    with pytest.raises(ValueError):
        _region_body(spans=3, steps=21)



def _cube(body, spans=60, steps=101):
    from galerkin.mesh3d import box_mesh
    from galerkin.phase_change3d import solve_phase_change_heat_3d
    side, k, h, rise, rc = body
    mesh = box_mesh(side, side, side, 4, 4, 4)
    material = {"domain": dict(thermal_conductivity=k, volumetric_heat_capacity=rc, solidus_temperature=1300.0,
                               liquidus_temperature=1360.0, volumetric_latent_heat=1.8e9)}
    span = spans * rc * side / (6 * h)
    return solve_phase_change_heat_3d(mesh, regions=material, time=np.linspace(0.0, span, steps),
                                      initial_temperature=np.full(mesh.num_nodes, TA + rise), prescribed_temperature={},
                                      convection={t: (h, TA) for t in ("x0", "x1", "y0", "y1", "z0", "z1")})


@pytest.mark.parametrize("name", sorted(BODIES))
def test_the_3d_solve_runs_through(name):
    result = _cube(BODIES[name])
    assert np.max(np.abs(np.asarray(result.temperature)[-1] - TA)) < 1e-8


def test_a_leak_in_the_3d_solve_is_refused_while_heat_flows(monkeypatch):
    from galerkin import _phase_change_regions as regions
    # copper at 1e-7: accepted by the shift without the guard, refused with it. Leak scans on steel and copper
    # (1e-6 to 1e-10) give the same verdicts as the solve before the shift.
    monkeypatch.setattr(regions, "edge_conduction", _leaking(regions.edge_conduction, 1e-7))
    with pytest.raises(ValueError):
        _cube(BODIES["copper 5 mm"], spans=3, steps=21)
