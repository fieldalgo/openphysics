# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fsi.solve_transient_fsi_2d: our own computed values on the stage-3 cases (slow; regression values, not
criteria). The registered checks and their verdicts, met or not, are in docs/packages/galerkin/fsi.md and the
register of criteria not met; this file pins what the final code computes so that a change shows.

- E: the plate cavity of fsi_transient_cases (released from tip deflection 0.03, to 0.5 s) at dt = 0.01, 0.005 and
  0.0025, IQN-ILS: the largest energy defect max |delta| / E(0), the tip u_y at 0.5 s, the two sides' interface
  works (trapezoid of the recorded powers) and the iterations per step. The registered size bound (2e-2 at
  dt = 0.01) is met and asserted; the registered order is not met and is not asserted.
- S (post hoc check, met): FSI1 on B1 started from the steady coupled state (steady fluid velocity and solid
  displacement, zero solid velocity, the solid's initial acceleration set to zero, its steady equilibrium) stays
  within 1e-5 (relative) of it in u_x(A), u_y(A), drag and lift over 10 steps of 0.5 s.
- M at p = 0.7 (post hoc load; registered at p = 1, not met): the block of the oscillating channel flow, mesh 1,
  dt = 0.004, its first 0.2 s (50 steps, a little over one period): the iterations and restarts of every step (it
  restarts at steps 2, 22, 24 and 42) and the face's mean displacement every tenth step, pinned in total and to
  1e-5 of the largest value, since the per-step counts differ between CPUs. The frequency run over 0.45 s takes about 10 minutes and is kept
  with the study records.
"""
import numpy as np
import pytest

import fsi_cases as fc
import fsi_transient_cases as c
import galerkin.fsi as fsi
from galerkin import _transient_flow as flow
from galerkin.fsi import solve_transient_fsi_2d

pytestmark = pytest.mark.slow

WALL = {"left": (0.0, 0.0), "bottom": (0.0, 0.0), "top": (0.0, 0.0)}

# Our values on the final code (regression, not benchmark or closed-form values).
E_VALUES = {
    0.01: dict(defect=0.0024448480191662054, tip=-0.0056143828875472365, w_solid=-0.000375480033703635,
               w_fluid=-0.00037629275265688405, iterations_mean=3.42, iterations_max=5),
    0.005: dict(defect=0.00230201750910534, tip=-0.00569820125687455, w_solid=-0.0003744882220810203,
                w_fluid=-0.00037528402275865415, iterations_mean=3.24, iterations_max=6),
    0.0025: dict(defect=0.0025469916517557455, tip=-0.0057379041512218175, w_solid=-0.0003735945536586569,
                 w_fluid=-0.00037672196102223597, iterations_mean=3.14, iterations_max=6),
}
M_ITERATIONS = (7, 14, 9, 7, 10, 10, 10, 10, 10, 20, 17, 11, 25, 10, 10, 12, 10, 9, 10, 11, 9, 32, 9, 36, 10, 12, 11,
                11, 35, 14, 13, 14, 18, 13, 10, 12, 13, 12, 17, 12, 10, 25, 10, 11, 12, 9, 15, 17, 17, 13)
M_RESTARTS = tuple(1 if k in (2, 22, 24, 42) else 0 for k in range(1, 51))   # restarts at these steps
M_FACE_EVERY_TENTH = (-4.954087481221482e-05, 8.267616599720298e-07, 4.590235508356287e-05, 9.306595208157072e-06,
                      -4.034800464936792e-05, -1.7410272360838355e-05)


def _trapezoid(f, dt):
    f = np.asarray(f)
    return float(np.sum(0.5 * (f[1:] + f[:-1]) * dt))


@pytest.fixture(scope="module")
def cavity():
    mesh = c.plate_cavity()
    _solid, u0, _q = c.plate_start(mesh)
    return mesh, u0


@pytest.mark.parametrize("dt", sorted(E_VALUES, reverse=True))
def test_e_energy_values(cavity, dt, record_property):
    mesh, u0 = cavity
    n = int(round(0.5 / dt))
    r = solve_transient_fsi_2d(mesh, mass_density=c.RHO_F, dynamic_viscosity=c.MU_F, prescribed_velocity=WALL,
                               youngs_modulus=c.E_S, poisson_ratio=c.NU_S, solid_mass_density=c.RHO_S,
                               prescribed_displacement={"clamp": (0.0, 0.0)}, time=np.arange(n + 1) * dt,
                               initial_displacement=u0)
    es = np.asarray(r.solid.kinetic_energy) + np.asarray(r.solid.strain_energy)
    ef = np.asarray(r.fluid_kinetic_energy)
    t = np.asarray(r.time)
    dissipated = np.concatenate([[0], np.cumsum(0.5 * (np.asarray(r.viscous_dissipation)[1:]
                                                       + np.asarray(r.viscous_dissipation)[:-1]) * dt)])
    flux = np.concatenate([[0], np.cumsum(0.5 * (np.asarray(r.outflow_kinetic_flux)[1:]
                                                 + np.asarray(r.outflow_kinetic_flux)[:-1]) * dt)])
    e0 = es[0] + ef[0]
    got = dict(defect=float(np.max(np.abs(es + ef + dissipated + flux - e0)) / e0),
               tip=float(r.solid.evaluate([(0.4, 0.5)])[-1, 0, 1]),
               w_solid=_trapezoid(r.interface_power_solid, dt), w_fluid=_trapezoid(r.interface_power_fluid, dt),
               iterations_mean=float(np.mean(r.coupling_iterations)), iterations_max=int(max(r.coupling_iterations)))
    record_property("values", got)
    assert len(t) == n + 1 and r.coupling_restarts == (0,) * n
    if dt == 0.01:
        assert got["defect"] <= 2e-2                         # the registered size bound (met)
    for key, value in E_VALUES[dt].items():
        assert got[key] == pytest.approx(value, rel=1e-6), (key, got[key], value)


def test_s_from_the_steady_state_stays_there(record_property):
    mesh = fc.benchmark_meshes(1)[-1]
    youngs = fc.lame_to_youngs(0.5e6, 0.4)
    bc = fc.flow_conditions(0.2)
    steady = fsi.solve_fsi_steady_2d(mesh, mass_density=1000.0, dynamic_viscosity=1.0, prescribed_velocity=bc,
                                     youngs_modulus=youngs, poisson_ratio=0.4,
                                     prescribed_displacement={"cylinder": (0.0, 0.0)})
    a_steady = steady.solid.evaluate([fc.POINT_A])[0]
    f_steady = fsi.fluid_boundary_force(steady.flow, ("cylinder", "interface"), mass_density=1000.0,
                                        dynamic_viscosity=1.0)
    fluid, fmap = fsi.region_submesh(mesh, "fluid")
    solid, smap = fsi.region_submesh(mesh, "solid")
    t, dt = flow.times(np.arange(11) * 0.5)
    lam, mus = fsi._lame(youngs, 0.4)
    timed = {k: ((lambda f: (lambda x, y, _t: f(x, y)))(v) if callable(v) else v) for k, v in bc.items()}
    open_tags = [k for k in fluid.boundary_edges if k != "interface" and k not in bc]
    coupled = fsi._Coupling(fluid, fmap, solid, smap, t, dt, 1000.0, 1.0, timed, open_tags, lam, mus, 1000.0,
                            {"cylinder": (0.0, 0.0)}, None, np.asarray(steady.flow.velocity),
                            np.asarray(steady.solid.displacement), None, "iqn-ils", 1e-6, 100, 8, "area", 2)
    coupled.sstep.a[coupled.sstep.free] = 0.0                # the steady equilibrium (no fluid force at time[0])
    for k in range(1, len(t)):
        coupled.step(k)
    r = coupled.result()
    a = r.solid.evaluate([fc.POINT_A])[:, 0, :]
    f = fsi.fluid_boundary_force_history(r.flow, ("cylinder", "interface"), mass_density=1000.0,
                                         dynamic_viscosity=1.0)
    drift = max(float(np.max(np.abs(a[:, 0] / a_steady[0] - 1))), float(np.max(np.abs(a[:, 1] / a_steady[1] - 1))),
                float(np.max(np.abs(f[:, 0] / f_steady[0] - 1))), float(np.max(np.abs(f[:, 1] / f_steady[1] - 1))))
    record_property("drift", drift)
    assert drift <= 1e-5, drift


def test_m_start_at_p07(record_property):
    mesh = c.block_channel(1)
    _solid, u0, face_mean = c.block_start(mesh, 0.7)
    r = solve_transient_fsi_2d(mesh, mass_density=1.0, dynamic_viscosity=c.MU_M,
                               prescribed_velocity={"wall": (0.0, 0.0)}, youngs_modulus=c.E_B, poisson_ratio=c.NU_B,
                               solid_mass_density=c.RHO_B, prescribed_displacement={"clamp": (0.0, 0.0)},
                               time=np.arange(51) * 0.004, initial_displacement=u0, iteration_limit=200)
    y = face_mean(np.asarray(r.solid.displacement))[::10]
    record_property("iterations", r.coupling_iterations)
    record_property("restarts", r.coupling_restarts)
    record_property("face", y.tolist())
    # The per-step counts are those of one CPU: under OPENBLAS_CORETYPE=Haswell a step converges one iteration later
    # (a change near the tolerance), and the path after it differs within the coupling tolerance. So the counts are
    # pinned in total, within 15 %, and the face values to 1e-5 of their largest (coupling tolerance 1e-6).
    assert abs(sum(r.coupling_iterations) / sum(M_ITERATIONS) - 1) <= 0.15, sum(r.coupling_iterations)
    assert max(r.coupling_iterations) <= 2 * max(M_ITERATIONS) and sum(r.coupling_restarts) <= 2 * sum(M_RESTARTS)
    ref = np.array(M_FACE_EVERY_TENTH)
    assert np.max(np.abs(y - ref)) <= 1e-5 * np.max(np.abs(ref)), (y, ref)
