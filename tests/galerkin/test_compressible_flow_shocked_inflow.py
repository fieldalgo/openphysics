# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.compressible_flow: a shock that reaches a SupersonicInflow is counted (shocked_inflow_edge_stages) and
reported for the final state, and a started supersonic channel counts nothing (X1 of the compressible2d steady
review; lab registration X1, gate G1's engine part and the bitwise part of G3 for the planar outputs)."""
import warnings

import numpy as np
import pytest

import galerkin.compressible_flow as cf
from galerkin.mesh import rectangle_mesh

G = 1.4
RHO, P, C = 1.4, 1.0, 1.0          # unit gas: c = 1


def channel(outflow, end_transits=8.0, mach=2.0):
    """A 1 x 0.1 channel of 20 x 2 cells, Mach 2 in through the left, ``outflow`` on the right, slip walls."""
    mesh = rectangle_mesh(1.0, 0.1, 20, 2)
    u = mach * C
    inflow = cf.SupersonicInflow(mass_density=RHO, prescribed_velocity=(u, 0.0), pressure=P)
    bc = {"left": inflow, "right": outflow, "top": cf.SlipWall(), "bottom": cf.SlipWall()}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = cf.solve_compressible_flow_2d(mesh, gas=cf.IdealGas(heat_capacity_ratio=G, specific_gas_constant=1.0 / G),
                                          initial_mass_density=RHO, initial_velocity=(u, 0.0), initial_pressure=P,
                                          boundary_conditions=bc, end_time=end_transits * 1.0 / (u + C))
    return r, [str(w.message) for w in caught]


def test_a_back_pressure_that_drives_a_shock_out_of_the_inflow_is_counted():
    # 8 times the inflow pressure (above the normal-shock ratio 4.5 at Mach 2) drives the shock upstream to the inlet
    r, words = channel(cf.SubsonicOutflow(pressure=8.0 * P))
    assert r.shocked_inflow_edge_stages > 0
    assert r.misuse_edge_stages_by_tag["shocked_inflow_edge_stages"]["left"] == r.shocked_inflow_edge_stages
    assert r.shocked_inflow_edges_at_end_by_tag["left"] == (2, 2)
    assert r.misuse_last_time_by_tag["shocked_inflow_edge_stages"]["left"] == pytest.approx(float(r.time[-1]))
    assert any(w.startswith("SupersonicInflow 'left': at ") and "(2 of its 2 supersonically entering edges at the end)"
               in w for w in words)
    # the gas next to the inlet is subsonic at the end (the independent check of the count)
    first = np.asarray(r.cell_centroids)[:, 0] < 0.05
    assert float(np.max(r.mach_number[-1][first])) < 1.0


def test_a_started_supersonic_channel_counts_nothing():
    r, words = channel(cf.SupersonicOutflow())
    assert r.shocked_inflow_edge_stages == 0
    assert r.shocked_inflow_edges_at_end_by_tag["left"] == (0, 2)
    assert "left" not in r.misuse_edge_stages_by_tag["shocked_inflow_edge_stages"]
    assert not any(w.startswith("SupersonicInflow") for w in words)


def test_an_inflow_the_stream_does_not_cross_supersonically_is_not_counted():
    # the far field along the stream (the wedge example's top): the prescribed state enters at a normal Mach number
    # of 0, so the edge is never counted, whatever reaches it (named on the page as not covered)
    mesh = rectangle_mesh(1.0, 0.1, 20, 2)
    side = cf.SupersonicInflow(mass_density=RHO, prescribed_velocity=(2.0, 0.0), pressure=P)
    bc = {"left": side, "top": side, "right": cf.SubsonicOutflow(pressure=8.0 * P), "bottom": cf.SlipWall()}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = cf.solve_compressible_flow_2d(mesh, gas=cf.IdealGas(heat_capacity_ratio=G, specific_gas_constant=1.0 / G),
                                          initial_mass_density=RHO, initial_velocity=(2.0, 0.0), initial_pressure=P,
                                          boundary_conditions=bc, end_time=8.0 / 3.0)
    assert "top" not in r.shocked_inflow_edges_at_end_by_tag
    assert "top" not in r.misuse_edge_stages_by_tag["shocked_inflow_edge_stages"]


@pytest.mark.parametrize("mach", [1.5, 3.0])
def test_the_condition_is_the_inward_normal_mach_number_of_both_states(mach):
    n = np.array([[-1.0, 0.0], [0.0, 1.0]])                 # outward normals: a left side, a top side
    cond = cf.SupersonicInflow(mass_density=RHO, prescribed_velocity=(mach, 0.0), pressure=P)
    inside = np.array([[RHO, 0.9, 0.0, P], [RHO, 0.9, 0.0, P]])             # Mach 0.9 along x
    assert cf._shocked_inflow(inside, n, cond, G).tolist() == [True, False]
    inside[:, 1] = 1.1                                                        # supersonic inside: not counted
    assert cf._shocked_inflow(inside, n, cond, G).tolist() == [False, False]
