# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""galerkin.compressible_flow with coordinate_system="axisymmetric": the registered checks R1 (a uniform state stays
uniform: the hoop-pressure source balances the r-weighted pressure flux exactly), the totals over the revolution
and the injections (a), (b), (d) and (e). R2-R6 are judged in the study; R7 (planar outputs bitwise unchanged) was
checked against the base commit."""

import math

import numpy as np
import pytest
from galerkin import compressible_flow as cf

import compressible_cases as cc

G, R = 1.4, 287.05
RHO, P = 1e5 / (R * 300.0), 1e5
C = math.sqrt(G * P / RHO)


@pytest.fixture(scope="module")
def mesh():
    if cc.gmsh_command() is None:
        pytest.skip("gmsh is not available")
    return cc.unstructured_rectangle(0.25, 0.5, 0.025, sides=("inlet", "wall", "outlet", "axis"))


def uniform(mesh, mach, steps=60):
    w = mach * C
    if mach >= 1:
        bc = {"inlet": cf.SupersonicInflow(mass_density=RHO, prescribed_velocity=(0.0, w), pressure=P),
              "outlet": cf.SupersonicOutflow()}
    elif mach > 0:
        bc = {"inlet": cf.SubsonicInflow(total_pressure=P * (1 + 0.2 * mach ** 2) ** 3.5,
                                         total_temperature=300.0 * (1 + 0.2 * mach ** 2), flow_direction=(0.0, 1.0)),
              "outlet": cf.SubsonicOutflow(pressure=P)}
    else:
        bc = {"inlet": cf.SlipWall(), "outlet": cf.SlipWall()}
    bc["wall"] = cf.SlipWall()
    end = steps * 0.5 * 0.006 / (w + C)
    return cf.solve_compressible_flow_2d(mesh, initial_mass_density=RHO, initial_velocity=(0.0, w), initial_pressure=P,
                                         boundary_conditions=bc, end_time=end, coordinate_system="axisymmetric")


def change(r, mach):
    w = mach * C
    return max(float(np.max(np.abs(r.density[-1] / RHO - 1))), float(np.max(np.abs(r.pressure[-1] / P - 1))),
               float(np.max(np.abs(r.velocity[-1] - np.array([0.0, w])))) / (w + C))


@pytest.mark.parametrize("mach", [0.0, 0.5, 2.0])
def test_r1_a_uniform_state_stays_uniform(mesh, mach):
    r = uniform(mesh, mach)
    assert r.step_count >= 50
    assert change(r, mach) <= 1e-12
    assert isinstance(r, cf.CompressibleFlowAxisymmetricResult) and r.BASIS == "axisymmetric"


def test_the_totals_are_over_the_revolution(mesh):
    r = uniform(mesh, 2.0)
    t = float(r.time[-1])
    out = r.boundary_tags.index("outlet")
    w = 2.0 * C
    exact = (RHO * w * w + P) * math.pi * 0.25 ** 2 * t                 # the axial momentum out through z = 0.5
    assert r.boundary_impulse[out, 1] == pytest.approx(exact, rel=1e-12)
    assert r.boundary_impulse[out, 0] == 0.0
    # the per-step records, also over the revolution (the last step's values)
    area = math.pi * 0.25 ** 2
    assert r.boundary_mass_flow[-1, out] == pytest.approx(RHO * w * area, rel=1e-12)
    assert r.boundary_force[-1, out, 1] == pytest.approx((RHO * w * w + P) * area, rel=1e-12)
    assert np.all(r.boundary_force[:, :, 0] == 0.0)
    assert r.boundary_pressure_integral[-1, out] == pytest.approx(P * area, rel=1e-12)
    assert r.UNITS["boundary_mass_flow"] == "kg/s" and len(r.step_time) == r.step_count


@pytest.mark.parametrize("key, value", [("axis_source_sign", 0.0), ("axis_source_sign", -1.0),
                                        ("axis_face_at_vertex", True)])
def test_injections_a_b_e_break_the_balance(mesh, monkeypatch, key, value):
    monkeypatch.setitem(cf.INJECT, key, value)
    try:
        r = uniform(mesh, 0.0, steps=20)
    except (cf.CompressibleFlowPositivityError, cf.CompressibleFlowCollapseError):
        return                                         # the flipped source empties cells, or the flow is refused
    assert change(r, 0.0) > 1e-3


def test_injection_d_two_pi(mesh, monkeypatch):
    monkeypatch.setitem(cf.INJECT, "axis_without_two_pi", True)
    r = uniform(mesh, 2.0, steps=20)
    out = r.boundary_tags.index("outlet")
    exact = (RHO * (2.0 * C) ** 2 + P) * math.pi * 0.25 ** 2 * float(r.time[-1])
    assert abs(r.boundary_impulse[out, 1] / exact - 1) > 0.5


def test_refusals(mesh):
    bc = {"inlet": cf.SlipWall(), "outlet": cf.SlipWall(), "wall": cf.SlipWall()}
    kw = dict(initial_mass_density=RHO, initial_velocity=(0.0, 0.0), initial_pressure=P, end_time=1e-6)
    with pytest.raises(ValueError, match="symmetry axis"):
        cf.solve_compressible_flow_2d(mesh, boundary_conditions={**bc, "axis": cf.SlipWall()},
                                      coordinate_system="axisymmetric", **kw)
    with pytest.raises(ValueError, match="no condition"):
        cf.solve_compressible_flow_2d(mesh, boundary_conditions=bc, **kw)        # planar: the axis needs one
    with pytest.raises(ValueError, match="coordinate_system"):
        cf.solve_compressible_flow_2d(mesh, boundary_conditions=bc, coordinate_system="polar", **kw)
    with pytest.raises(ValueError, match="Euler equations only"):
        cf.solve_compressible_flow_2d(mesh, boundary_conditions=bc, coordinate_system="axisymmetric",
                                      transport_model=cf.ConstantTransport(dynamic_viscosity=1e-5,
                                                                           thermal_conductivity=0.02), **kw)
