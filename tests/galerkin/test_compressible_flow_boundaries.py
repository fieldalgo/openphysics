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
        higher = _tube(cf.SubsonicOutflow(pressure=20.0))
    x = high.cell_centroids[:, 0]
    exit_cells = x > 0.9
    assert high.pressure[-1][exit_cells].mean() > 4.5
    assert higher.pressure[-1][exit_cells].mean() > high.pressure[-1][exit_cells].mean()
    assert high.ignored_outflow_pressure_edge_stages == 0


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
    with pytest.raises(TypeError, match="initial_velocity"):
        cf.solve_compressible_flow_2d(mesh, **{**options, "initial_velocity": 2.0})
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
    result = cf.solve_compressible_flow_2d(mesh, gas=cc.UNIT_GAS, initial_mass_density=1.0,
                                           initial_velocity=(-0.3, 0.0), initial_pressure=1.0,
                                           boundary_conditions=bc, end_time=0.05)
    assert result.outflow_backflow_edge_stages > 0
    forward = cf.solve_compressible_flow_2d(mesh, gas=cc.UNIT_GAS, initial_mass_density=1.0,
                                            initial_velocity=(0.3, 0.0), initial_pressure=1.0,
                                            boundary_conditions={**bc, "left": cf.SupersonicOutflow()},
                                            end_time=0.05)
    assert forward.outflow_backflow_edge_stages == 0


@pytest.mark.parametrize("mach,warned", [(0.05, True), (0.5, False)])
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
