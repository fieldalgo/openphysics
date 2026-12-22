# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fsi on the steady Turek–Hron benchmark FSI1 (validation; checks registered 2026-12-22).

FSI1: rho_s = rho_f = 1000 kg/m^3, nu_s = 0.4, mu_s = 0.5e6 Pa, nu_f = 1e-3 m^2/s, mean inflow 0.2 m/s (Re 20).
Reference: Turek, Hron, Razzaq, Wobker and Schäfer, LNCSE 73 (2010), Table 2, method 3, finest row
(fsi_cases.FSI1_REFERENCE). Meshes B1 < B2 < B3 (fsi_cases.benchmark_meshes).

- F1: on B3, u_y(A) within 3 %, u_x(A) within 5 %, drag within 1.0 %, lift within 5 %.
- G1: the errors of u_y(A) and of the drag fall from B1 to B3.
- M1: FSI1 on B2 with the mesh extension's stiffness 1 instead of 1/area: u_y(A) and drag change by <= 0.5 %.
- N1: every coupled solve converges (the coupling within 50 iterations).
"""
import numpy as np
import pytest

import fsi_cases as fc
from galerkin.fsi import fluid_boundary_force, solve_fsi_steady_2d

pytestmark = pytest.mark.slow
RHO, MU = 1000.0, 1.0
REF = fc.FSI1_REFERENCE


def _fsi1(mesh, stiffness="area"):
    r = solve_fsi_steady_2d(mesh, mass_density=RHO, dynamic_viscosity=MU, prescribed_velocity=fc.flow_conditions(0.2),
                            youngs_modulus=fc.lame_to_youngs(0.5e6, 0.4), poisson_ratio=0.4,
                            prescribed_displacement={"cylinder": (0.0, 0.0)}, mesh_stiffness=stiffness)
    ux, uy = r.solid.evaluate([fc.POINT_A])[0]
    drag, lift = fluid_boundary_force(r.flow, ("cylinder", "interface"), mass_density=RHO, dynamic_viscosity=MU)
    return r, {"ux_A": float(ux), "uy_A": float(uy), "drag": float(drag), "lift": float(lift)}


@pytest.fixture(scope="module")
def levels():
    meshes = fc.benchmark_meshes(3)
    return meshes, [_fsi1(m) for m in meshes]


def test_n1_every_coupled_solve_converges(levels, record_property):
    _meshes, runs = levels
    record_property("coupling_iterations", [len(r.coupling_history) for r, _v in runs])
    for r, _v in runs:
        assert r.coupling_history[-1] <= 1e-8


def test_f1_fsi1_on_b3(levels, record_property):
    _meshes, runs = levels
    v = runs[-1][1]
    rel = {k: v[k] / REF[k] - 1 for k in REF}
    record_property("b3", v)
    record_property("relative", rel)
    assert abs(rel["uy_A"]) <= 0.03, rel
    assert abs(rel["ux_A"]) <= 0.05, rel
    assert abs(rel["drag"]) <= 0.010, rel
    assert abs(rel["lift"]) <= 0.05, rel


def test_g1_errors_fall_with_the_mesh(levels, record_property):
    _meshes, runs = levels
    err = {k: [abs(v[k] - REF[k]) for _r, v in runs] for k in ("uy_A", "drag")}
    record_property("errors", err)
    for k, e in err.items():
        assert e[0] > e[1] > e[2], (k, e)


def test_m1_the_mesh_extension_hardly_matters(levels, record_property):
    meshes, runs = levels
    _r, uniform = _fsi1(meshes[1], "uniform")
    area = runs[1][1]
    change = {k: uniform[k] / area[k] - 1 for k in ("uy_A", "drag")}
    record_property("change", change)
    for k, c in change.items():
        assert abs(c) <= 0.005, (k, c)
