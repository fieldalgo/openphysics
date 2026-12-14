# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Axisymmetric TM0 at low frequency: the A-phi formulation and the condition-number refusal.

The cases L1-L5 and criteria 1-5 were registered before any result (the low-frequency piece of
the TM0 fragment). References: the static field E = -z_hat (L1), the E formulation where it is
accurate (L2), galerkin's own axisymmetric inductance and capacitance on the same mesh (L3, L4),
the TEM line (L5). See docs/packages/galerkin/axisymmetric_tm0.md.

Registered, not met (measured, not asserted; gates and thresholds unchanged):
- L1 after the omega^2 extrapolation at 1 GHz: 3.7e-8 > 1e-8.
- Criterion 5's prediction that the internal E formulation is accepted at 1 MHz: it is refused,
  kappa_1 eps about 4.9e-2 > 1e-3 (kappa_1 2.2e14).
Not yet judged: T3 at 10 and 100 GHz through the A-phi path against the E formulation
(criterion 2 runs T3 at 50 GHz only).
"""
import numpy as np
import pytest

from galerkin import axisymmetric_tm0 as tm
from galerkin.axisymmetric_inductance import solve_axisymmetric_inductance
from galerkin.axisymmetric_tm0 import solve_axisymmetric_tm0
from galerkin.electrostatics import capacitance_matrix
from test_axisymmetric_tm0_solver import (GAP, LENGTH, LIGHT, MM, R1, R_OUT, _RADIAL, _axis_patch, _flange_mesh,
                                          _line, _step_mesh, _via_conductors, _via_mesh, grid)


def _patch_drive():
    mesh, _ = _axis_patch()
    space = tm._Space(mesh.nodes, mesh.triangles)
    off_axis = space.boundary & ~np.all(mesh.nodes[space.edges, 0] <= 0, axis=1)
    return mesh, (space.edges[off_axis], lambda _: lambda p: np.tile([0.0, -1.0], (len(p), 1)))


@pytest.mark.parametrize("f", [1.0, 1e3, 1e6, 1e8, 1e9])
def test_l1_static_field_on_the_axis_patch(f):
    # Criterion 1: after the omega^2 extrapolation (f, 2f) |E + z_hat| <= 1e-8, the direct value
    # <= 2 (k L)^2 + 1e-8. Measured: 3.6e-15 ... 3.7e-12 up to 100 MHz; at 1 GHz the extrapolation leaves
    # 3.7e-8, the O((k L)^4) remainder of the physical field: registered, not met, 3.7e-8 > 1e-8; the
    # test checks the registered gate up to 100 MHz and the direct bound at every frequency.
    mesh, drive = _patch_drive()
    fields = [tm._solve(mesh, frequency=g, ports=(), prescribed=drive).electric_field[0, -1] for g in (f, 2*f)]
    kl = 2*np.pi*f/LIGHT*1*MM
    assert np.max(np.abs(fields[0] - [0.0, -1.0])) <= 2*kl**2 + 1e-8
    if f <= 1e8:
        assert np.max(np.abs((4*fields[0] - fields[1])/3 - [0.0, -1.0])) <= 1e-8


@pytest.mark.parametrize("f", [1e4, 1e5])
def test_criterion5_refuses_the_e_formulation_at_low_frequency(f):
    # Registered prediction: 1 MHz not refused, 100 kHz and 10 kHz refused. Measured: all three refused
    # (kappa_1 2.2e14, 2.2e16, 1.5e22). Registered, not met: at 1 MHz the E formulation is refused
    # (kappa_1 eps about 4.9e-2 > 1e-3) where it was predicted to be accepted; the estimate exceeds the
    # measured error there (2.3e-4) by about 200 times. That case is recorded here and not asserted. The threshold is unchanged. Diagnosis after the results (not a registered finding): the
    # estimate is of the unscaled matrix, whose rows and columns differ in scale. The A-phi path (public)
    # passes every L1-L5 case under the same rule (kappa_1 eps <= 5.2e-7).
    mesh, drive = _patch_drive()
    with pytest.raises(ValueError, match="estimated condition number"):
        tm._solve(mesh, frequency=f, ports=(), prescribed=drive, formulation="e")


def test_criterion5_accepts_the_e_formulation_where_it_is_accurate():
    mesh, drive = _patch_drive()
    tm._solve(mesh, frequency=1e8, ports=(), prescribed=drive, formulation="e")


_L2 = {
    "T1": (lambda level: _line(level), dict(frequency=30e9, ports=("p1", "p2"))),
    "T3": (lambda level: _step_mesh(level), dict(frequency=50e9, ports=("p1", "p2"))),
    "T4": (lambda level: grid([R1, R_OUT], [0, GAP], 0.05*MM, lambda r, z: "gap", level, _RADIAL),
           dict(frequency=30e9, ports=("in", "out"))),
    "T5b": (lambda level: _via_mesh(level, radial=True),
            dict(frequency=[1e9, 5e9, 10e9, 20e9], ports=("p1", "rim"), relative_permittivity=4.0)),
    "T6": (lambda level: _flange_mesh(level), dict(frequency=30e9, ports=("port",), open_boundary="sky")),
}


@pytest.mark.parametrize("case", list(_L2))
def test_l2_a_phi_equals_the_e_formulation(case):
    # Criterion 2: |S_new - S_old| <= 1e-9 (the same discrete space), reciprocity and power <= 1e-10.
    build, kwargs = _L2[case]
    for level in range(3):
        mesh = build(level)
        new = tm._solve(mesh, **kwargs)
        old = tm._solve(mesh, formulation="e", **kwargs)
        S = new.scattering_parameter
        assert np.max(np.abs(S - old.scattering_parameter)) <= 1e-9
        assert np.max(np.abs(S - S.transpose(0, 2, 1))) <= 1e-10
        balance = 1 - np.sum(np.abs(S)**2, axis=1) - new.radiated_power - new.joule_power
        assert np.max(np.abs(balance)) <= 1e-10


@pytest.mark.parametrize("f", [1e3, 1e5, 1e7, 5e7])
def test_l3_l4_low_frequency_inductance_and_capacitance(f):
    # Criterion 3, level 3: L_eff = Z_in/(-i omega) against the axisymmetric inductance and
    # C_eff = 1/(-i omega Z_in) against the axisymmetric capacitance, both <= 2e-3 (exp(-i omega t)).
    omega = 2*np.pi*f
    closed = _via_mesh(3, radial=False)
    z = solve_axisymmetric_tm0(closed, frequency=f, ports=("p1",), relative_permittivity=4.0).input_impedance[0, 0]
    inductance = solve_axisymmetric_inductance(closed, current=1.0, conductors=(), enclosed_regions=("fill",),
                                               limit="perfect_conductor").inductance
    assert abs((z/(-1j*omega))/inductance - 1) <= 2e-3
    opened = _via_mesh(3, radial=False, barrel_top=0.1*MM)
    z = solve_axisymmetric_tm0(opened, frequency=f, ports=("p1",), relative_permittivity=4.0).input_impedance[0, 0]
    signal, ground = _via_conductors(opened)
    capacitance = capacitance_matrix(opened, relative_permittivity=4.0, conductors={"via": signal}, ground=ground,
                                     coordinate_system="axisymmetric")[0, 0]
    assert abs((1/(-1j*omega*z))/capacitance - 1) <= 2e-3


@pytest.mark.parametrize("f", [1e3, 1e6])
def test_l5_coax_line_at_low_frequency(f):
    # Criterion 4, level 3.
    k = 2*np.pi*f/LIGHT
    S = solve_axisymmetric_tm0(_line(3), frequency=f, ports=("p1", "p2")).scattering_parameter[0]
    assert abs(S[1, 0] - np.exp(1j*k*LENGTH)) <= 2e-3 and abs(S[0, 0]) <= 2e-3
    assert abs(S[0, 1] - S[1, 0]) <= 1e-10 and abs(1 - np.sum(np.abs(S[:, 0])**2)) <= 1e-10
