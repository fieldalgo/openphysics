# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A body cooled to its ambient by convection, far from its melting range, is not refused by the phase-change solve.

With a small h L/k the step's rows round at eps k |T - T_s| per edge (the Kirchhoff variable counts from the
solidus), above a uniform error's part of each row, while the edge terms cancel exactly in the summed balance: the
Newton iteration stopped at its rounding floor with an imbalance equal to the whole throughput, after some 47 to 60
time constants. The step now shifts every free node by one temperature, found by a secant, so that the sum balances,
and keeps the shift only if the rows still round at their floor.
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
HELD_OUT = {"aluminium": (0.02, 237.0, 10.0, 50.0, 2.4e6), "casting": (0.1, 30.0, 50.0, 400.0, 3.9e6)}


def cooled(body, lumped=True, spans=60, steps=101):
    side, k, h, rise, rc = body
    m = rectangle_mesh(side, side, 8, 8)
    span = spans * rc * side / (4 * h)
    return solve_phase_change_heat(m, thermal_conductivity=k, volumetric_heat_capacity=rc, volumetric_latent_heat=1.8e9,
                                   solidus_temperature=1300.0, liquidus_temperature=1360.0,
                                   time=np.linspace(0.0, span, steps), initial_temperature=np.full(m.num_nodes, TA + rise),
                                   prescribed_temperature={}, convection={t: (h, TA) for t in SIDES}, lumped_mass=lumped)


@pytest.mark.parametrize("lumped", [True, False])
@pytest.mark.parametrize("name", sorted(BODIES))
def test_a_body_cooled_to_its_ambient_runs_through(name, lumped):
    result = cooled(BODIES[name], lumped)
    assert np.max(np.abs(np.asarray(result.temperature)[-1] - TA)) < 1e-8


@pytest.mark.parametrize("name", sorted(HELD_OUT))
def test_held_out_bodies_over_200_time_constants(name):
    result = cooled(HELD_OUT[name], spans=200, steps=201)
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
