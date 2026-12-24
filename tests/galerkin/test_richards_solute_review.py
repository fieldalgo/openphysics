# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.richards_solute: the code review's cases (post hoc, each the reviewer's case as its gate).

- RV1: a concentration prescribed for one solute leaves the other solute's rows alone (it was set to 0 there).
- RV2: the solute entering through a prescribed-concentration tag is in that tag's rate; the public rates close the
  stored amount.
- RV3: a concentration pulse inside one step enters exactly when the concentration has integral(t0, t1).
- RV4: two atmospheric tags at a shared node weigh their concentrations by their own rain; a rainless tag beside a
  rainy one needs no concentration.
- RV5: central advection that overshoots the supplied range is named; upwind is not.
- RV7: a uniform concentration has no transverse ratio (its gradient is rounding); RV8: nor has a strip one element
  wide (no width to spread into).
- RV9: nor has it a longitudinal ratio (post hoc, recheck S6: the uniform ditch of RV7 was warned at 0.507 along the
  flow; 5.6 on this mesh); a varying one keeps it (RV6's column).
- RV6: the transverse ratio of a vertical column (nothing varies across the flow, but for its diagonals' trace) is
  below a tenth of the limit (post hoc; 0.019, it was 0.353).
"""
import math

import numpy as np

from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.richards import AtmosphericBoundary, ExponentialGardner
from galerkin.richards_solute import RANGE_SENTENCE, Solute, solve_richards_solute

KS = 1e-5
GARDNER = ExponentialGardner(residual_water_content=0.06, saturated_water_content=0.40, gardner_alpha=1.0,
                             saturated_hydraulic_conductivity=KS)
DOWN = (0.0, -1.0)


def strip(cells=50, width=0.02):
    return rectangle_mesh(width, 1.0, 1, cells)


def unit_gradient_flow(mesh, steps=40, dt=900.0):
    """h = -1 m and a top inflow K(-1) = Ks/e: the steady unit-gradient flow, drained at the bottom."""
    return dict(soil=GARDNER, gravity_direction=DOWN, time=np.arange(steps + 1) * dt, initial_pressure_head=-1.0,
                inward_volumetric_flux={"top": KS / math.e}, free_drainage=("bottom",))


def stored(r, n):
    return np.asarray(r.stored_species_per_depth[n])


def public_net(r, n):
    """sum over tags of the inward rates + the residual - the decay, times dt, per step (public fields only)."""
    t = np.asarray(r.time)
    rates = sum((np.asarray(v) for v in r.inward_species_rate_per_depth[n].values()), np.zeros(len(t)))
    rates = rates + np.asarray(r.residual_species_rate_per_depth[n]) - np.asarray(r.decay_species_rate_per_depth[n])
    return rates[1:] * np.diff(t)


def test_rv1_rv2_a_prescribed_solute_leaves_the_other_alone_and_its_inflow_is_reported():
    mesh = strip()
    flow = unit_gradient_flow(mesh)
    solutes = (Solute(name="A", longitudinal_dispersivity=0.01, transverse_dispersivity=0.001),
               Solute(name="B", longitudinal_dispersivity=0.01, transverse_dispersivity=0.001))
    r = solve_richards_solute(mesh, solutes=solutes, initial_concentration={"A": 0.0, "B": 1.0},
                              inflow_concentration={"top": {"B": 1.0}}, prescribed_concentration={"top": {"A": 1.0}},
                              **flow)
    b = np.asarray(r.concentration["B"])
    assert float(np.max(np.abs(b - 1.0))) <= 1e-11, float(np.max(np.abs(b - 1.0)))
    top = np.asarray(r.inward_species_rate_per_depth["A"]["top"])
    assert np.all(top[1:] > 0)
    for n in ("A", "B"):
        change = np.diff(stored(r, n))
        gross = sum((np.abs(np.asarray(v))[1:] * np.diff(np.asarray(r.time))
                     for v in r.inward_species_rate_per_depth[n].values()), np.zeros(len(change)))
        assert np.max(np.abs(change - public_net(r, n))) <= 1e-10 * float(np.max(gross)), n


class Pulse:
    """c = 1 between two times, else 0, with its exact integral."""

    def __init__(self, a, b):
        self.a, self.b = a, b

    def __call__(self, t):
        return 1.0 if self.a <= t <= self.b else 0.0

    def integral(self, t0, t1):
        return max(0.0, min(t1, self.b) - max(t0, self.a))


def test_rv3_a_pulse_inside_one_step_enters_exactly():
    mesh = strip(20)
    q = KS / math.e
    width = 0.02
    for lo, hi in ((0.52, 0.58), (0.20, 0.45), (0.45, 0.55)):
        flow = unit_gradient_flow(mesh, steps=1, dt=36000.0)
        r = solve_richards_solute(mesh, solutes=(Solute(name="s", longitudinal_dispersivity=0.01,
                                                        transverse_dispersivity=0.001),),
                                  initial_concentration={"s": 0.0},
                                  inflow_concentration={"top": {"s": Pulse(lo * 36000.0, hi * 36000.0)}}, **flow)
        entered = float(np.asarray(r.inward_species_rate_per_depth["s"]["top"])[1] * 36000.0)
        exact = q * width * (hi - lo) * 36000.0
        assert abs(entered - exact) <= 1e-12 * exact, (lo, hi, entered, exact)


def split_top(mesh, at):
    edges = mesh.boundary_edges["top"]
    xm = mesh.nodes[edges].mean(axis=1)[:, 0]
    tags = {k: v for k, v in mesh.boundary_edges.items() if k != "top"}
    tags["left_top"], tags["right_top"] = edges[xm < at], edges[xm >= at]
    return Mesh(mesh.nodes, mesh.triangles, {k: np.unique(v) for k, v in tags.items()}, tags)


def test_rv4_shared_atmospheric_nodes_weigh_by_their_own_rain():
    mesh = split_top(rectangle_mesh(1.0, 1.0, 20, 10), 0.5)
    flow = dict(soil=GARDNER, gravity_direction=DOWN, time=np.arange(11) * 600.0, initial_pressure_head=-1.0,
                free_drainage=("bottom",),
                atmospheric_boundary={"left_top": AtmosphericBoundary(potential_inward_volumetric_flux=1e-6),
                                      "right_top": AtmosphericBoundary(potential_inward_volumetric_flux=1e-8)})
    sol = (Solute(name="s", longitudinal_dispersivity=0.01, transverse_dispersivity=0.001),)
    r = solve_richards_solute(mesh, solutes=sol, initial_concentration={"s": 0.0},
                              inflow_concentration={"left_top": {"s": 0.0}, "right_top": {"s": 1.0}}, **flow)
    entered = sum(float(np.asarray(v)[1]) for v in r.inward_species_rate_per_depth["s"].values()
                  if True) - float(np.asarray(r.inward_species_rate_per_depth["s"]["bottom"])[1])
    assert abs(entered - 5e-9) <= 1e-9 * 5e-9, entered
    # a rainless tag beside a rainy one needs no concentration
    for dry in (0.0, -1e-8):
        flow["atmospheric_boundary"]["right_top"] = AtmosphericBoundary(potential_inward_volumetric_flux=dry)
        solve_richards_solute(mesh, solutes=sol, initial_concentration={"s": 0.0},
                              inflow_concentration={"left_top": {"s": 1.0}}, **flow)


def test_rv5_central_overshoot_is_named():
    mesh = strip(50)
    flow = unit_gradient_flow(mesh, steps=40, dt=900.0)
    sol = (Solute(name="s", longitudinal_dispersivity=0.001, transverse_dispersivity=0.0001),)
    named = {}
    for adv in ("central", "upwind"):
        r = solve_richards_solute(mesh, solutes=sol, initial_concentration={"s": 1.0},
                                  inflow_concentration={"top": {"s": 2.0}}, advection=adv, **flow)
        named[adv] = (float(np.nanmax(np.asarray(r.concentration["s"]))),
                      any(w.startswith(RANGE_SENTENCE) for w in r.warnings))
    assert named["central"][0] > 2.0 + 1e-3 and named["central"][1], named
    assert named["upwind"][0] <= 2.0 + 1e-9 and not named["upwind"][1], named


def test_rv6_a_vertical_column_has_no_transverse_ratio(record_property):
    mesh = strip(200, width=0.005)
    flow = unit_gradient_flow(mesh, steps=20, dt=900.0)
    sol = (Solute(name="s", longitudinal_dispersivity=0.05, transverse_dispersivity=0.005),)
    r = solve_richards_solute(mesh, solutes=sol, initial_concentration={"s": 0.0},
                              inflow_concentration={"top": {"s": 1.0}}, **flow)
    rt = float(np.max(np.asarray(r.maximum_transverse_numerical_dispersion_ratio)))
    record_property("rv6_transverse", rt)
    # the crosswind part a one-cell column's diagonals leave: measured 0.019 (it was 0.353), set post hoc at a tenth
    # of the limit, so the column never warns for it
    assert rt <= 0.1 * 0.22, rt
    assert float(np.max(np.asarray(r.maximum_numerical_dispersion_ratio))) > 0.0


def test_rv7_a_uniform_concentration_has_no_transverse_ratio():
    mesh = rectangle_mesh(1.0, 1.0, 10, 10)
    flow = dict(soil=GARDNER, gravity_direction=DOWN, time=np.arange(11) * 600.0, initial_pressure_head=-1.0,
                free_drainage=("bottom",),
                atmospheric_boundary={"top": AtmosphericBoundary(potential_inward_volumetric_flux=1e-6)})
    r = solve_richards_solute(mesh, solutes=(Solute(name="s", longitudinal_dispersivity=0.01,
                                                    transverse_dispersivity=0.001),),
                              initial_concentration={"s": 3.0}, inflow_concentration={"top": {"s": 3.0}}, **flow)
    assert float(np.max(np.asarray(r.maximum_transverse_numerical_dispersion_ratio))) == 0.0
    assert not any("across the flow" in w for w in r.warnings)


def test_rv8_a_strip_one_element_wide_has_no_transverse_ratio():
    mesh = strip(50, width=0.02)
    flow = unit_gradient_flow(mesh, steps=20, dt=900.0)
    r = solve_richards_solute(mesh, solutes=(Solute(name="s", longitudinal_dispersivity=0.01,
                                                    transverse_dispersivity=0.001),),
                              initial_concentration={"s": 0.0}, inflow_concentration={"top": {"s": 1.0}}, **flow)
    assert float(np.max(np.asarray(r.maximum_transverse_numerical_dispersion_ratio))) == 0.0


def test_rv9_a_uniform_concentration_has_no_longitudinal_ratio():
    mesh = rectangle_mesh(1.0, 1.0, 10, 10)
    flow = dict(soil=GARDNER, gravity_direction=DOWN, time=np.arange(11) * 600.0, initial_pressure_head=-1.0,
                free_drainage=("bottom",),
                atmospheric_boundary={"top": AtmosphericBoundary(potential_inward_volumetric_flux=1e-6)})
    r = solve_richards_solute(mesh, solutes=(Solute(name="s", longitudinal_dispersivity=0.01,
                                                    transverse_dispersivity=0.001),),
                              initial_concentration={"s": 3.0}, inflow_concentration={"top": {"s": 3.0}}, **flow)
    assert float(np.max(np.asarray(r.maximum_numerical_dispersion_ratio))) == 0.0
    assert not any("numerical dispersion" in w for w in r.warnings), r.warnings
