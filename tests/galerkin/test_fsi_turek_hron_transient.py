# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fsi solid dynamics and the transient flow on the Turek–Hron geometry (slow; checks registered
2026-12-22). Meshes as in test_fsi_turek_hron.py (fsi_cases.benchmark_meshes); the bar is the solid region, the
channel minus the cylinder and the bar is the fluid region.

- E1: the bar (rho_s = 1000, nu_s = 0.4, mu_s = 0.5e6) released at rest from its static deflection under g = 2 in -y
  and left free: over 9.1 s (about 10 periods) at dt = 0.005 on B2 the total energy (kinetic plus strain) stays within
  1e-3 of its start, max over t of |E(t) - E(0)| / E(0).
- E3 (registered over 10 s; met there, 1.0740 against 1.0721 Hz, see the documentation): here, to keep this file
  short, the run ends at 4 s (post hoc, 2026-12-22). The frequency over its last full period (consecutive maxima
  refined by a parabola) is pinned as a regression value, and checked against the first linear eigenfrequency (the
  solid's tangent at u = 0 and its mass, same mesh) within 1 % only: a single period of a motion started from rest
  carries a spread of about 1 % from the higher modes.
- Regression values (our own computed values, not benchmark values): the CSM3 motion (g = 2 from rest, dt = 0.005,
  B2, ending at 4 s; the documented comparison uses 10 s), mean and amplitude of u_y(A) and u_x(A) and its frequency
  over the last full period; the CFD3 flow (mean inflow 2 m/s with the smooth start of Turek et al. 2010, eq. (11)) on
  B1 at dt = 0.005, drag and lift at t = 1.5 s.
  The benchmark comparison of CSM3 and CFD3 itself is documented in docs/packages/galerkin/ale_navier_stokes.md.
"""
import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

import fsi_cases as fc
import galerkin.fsi as fsi
from galerkin.fsi import (fluid_boundary_force_history, region_submesh, solve_st_venant_kirchhoff_2d,
                          solve_st_venant_kirchhoff_dynamic_2d)
from galerkin.transient_navier_stokes import solve_transient_navier_stokes

pytestmark = pytest.mark.slow

RHO_S, NU_S, MU_S, G = 1000.0, 0.4, 0.5e6, 2.0
E_S = fc.lame_to_youngs(MU_S, NU_S)
CLAMP = {"cylinder": (0.0, 0.0)}


@pytest.fixture(scope="module")
def bar():
    return region_submesh(fc.benchmark_meshes(2)[-1], "solid")[0]


def _dynamic(bar, end, gravity, **extra):
    return solve_st_venant_kirchhoff_dynamic_2d(
        bar, youngs_modulus=E_S, poisson_ratio=NU_S, mass_density=RHO_S,
        time=np.arange(int(round(end / 0.005)) + 1) * 0.005, prescribed_displacement=CLAMP,
        body_force_density=(0.0, -RHO_S * gravity), **extra)


def test_e1_energy_of_the_free_bar(bar, record_property):
    static = solve_st_venant_kirchhoff_2d(bar, youngs_modulus=E_S, poisson_ratio=NU_S, prescribed_displacement=CLAMP,
                                          body_force_density=(0.0, -RHO_S * G))
    r = solve_st_venant_kirchhoff_dynamic_2d(bar, youngs_modulus=E_S, poisson_ratio=NU_S, mass_density=RHO_S,
                                             time=np.arange(1821) * 0.005, prescribed_displacement=CLAMP,
                                             initial_displacement=static.displacement)
    energy = np.asarray(r.kinetic_energy) + np.asarray(r.strain_energy)
    drift = float(np.max(np.abs(energy - energy[0])) / energy[0])
    record_property("drift", drift)
    assert drift <= 1e-3, drift


def _linear_frequency(bar):
    lam, mu = fsi._lame(E_S, NU_S)
    solid = fsi._Solid(bar, lam, mu)
    size = 2 * solid.n2
    rows = np.repeat(solid.dofs, 12, axis=1).ravel()
    cols = np.tile(solid.dofs, (1, 12)).ravel()
    K = sp.csr_matrix((solid.jacobian(np.zeros((len(solid.dofs), 12))).ravel(), (rows, cols)), (size, size))
    nn = RHO_S * np.einsum("tq,qi,qj->tij", solid.w, solid.N, solid.N)
    Me = np.zeros((len(solid.dofs), 12, 12))
    Me[:, :6, :6] = nn
    Me[:, 6:, 6:] = nn
    M = sp.csr_matrix((Me.ravel(), (rows, cols)), (size, size))
    held = fsi._held_tags(solid, CLAMP)[0][0]
    free = np.setdiff1d(np.arange(size), np.concatenate([held, held + solid.n2]))
    w2 = eigsh(K[free][:, free].tocsc(), k=1, M=M[free][:, free].tocsc(), sigma=0.0, which="LM")[0][0]
    return float(np.sqrt(w2) / (2 * np.pi))


E3_B2_4S = 1.0793610219898089      # regression value of the 4 s run (post hoc)


def test_e3_small_motion_has_the_linear_frequency(bar, record_property):
    r = _dynamic(bar, 4.0, 1e-4 * G)
    A = r.evaluate([fc.POINT_A])[:, 0, :]
    (_uy, _ux), f, _window = fc.last_period_by_maxima(np.asarray(r.time), A[:, 1], (A[:, 0],))
    f_lin = _linear_frequency(bar)
    record_property("frequency", f)
    record_property("linear", f_lin)
    assert f == pytest.approx(E3_B2_4S, rel=1e-6), f
    assert abs(f / f_lin - 1) <= 1e-2, (f, f_lin)


# Our own CSM3 and CFD3 values on the final code (regression, not benchmark values); see the module docstring.
CSM3_B2 = {"uy_mean": -0.06455824530412252, "uy_amplitude": 0.06493626944307321,
           "ux_mean": -0.014594847679409224, "ux_amplitude": 0.014594518739577799,
           "frequency": 1.0930021426366563}       # the 4 s run
# The CFD3 pair is the one on meshine's conforming Delaunay meshes; before that change of the mesh smoothing, which
# moves nodes only, it was 365.6890360895926 and 35.787694012707284.
CFD3_B1_T15 = {"drag": 365.6906972964922, "lift": 35.763562940005315}


def test_csm3_regression_values(bar, record_property):
    r = _dynamic(bar, 4.0, G)
    A = r.evaluate([fc.POINT_A])[:, 0, :]
    ((uy, auy), (ux, aux)), f, _window = fc.last_period_by_maxima(np.asarray(r.time), A[:, 1], (A[:, 0],))
    got = {"uy_mean": uy, "uy_amplitude": auy, "ux_mean": ux, "ux_amplitude": aux, "frequency": f}
    record_property("values", got)
    for key, value in CSM3_B2.items():
        assert got[key] == pytest.approx(value, rel=1e-6), (key, got[key], value)


def test_cfd3_start_regression_values(record_property):
    fluid = region_submesh(fc.benchmark_meshes(1)[-1], "fluid")[0]
    profile = fc.inflow(2.0)
    bc = {"inflow": lambda x, y, t: np.asarray(profile(x, y)) * fc.ramp(t), "wall": (0.0, 0.0),
          "cylinder": (0.0, 0.0), "interface": (0.0, 0.0)}
    r = solve_transient_navier_stokes(fluid, mass_density=1000.0, dynamic_viscosity=1.0, time=np.arange(301) * 0.005,
                                      initial_velocity=lambda x, y: np.zeros(np.shape(x) + (2,)), prescribed_velocity=bc)
    force = fluid_boundary_force_history(r, ("cylinder", "interface"), mass_density=1000.0, dynamic_viscosity=1.0)[-1]
    record_property("force", force.tolist())
    assert force[0] == pytest.approx(CFD3_B1_T15["drag"], rel=1e-6)
    assert force[1] == pytest.approx(CFD3_B1_T15["lift"], rel=1e-6, abs=1e-6 * abs(CFD3_B1_T15["drag"]))
