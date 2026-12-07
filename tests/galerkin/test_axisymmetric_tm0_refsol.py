# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""solve_axisymmetric_tm0 against refsol.axisymmetric_tm0, the independent TM0 references.

refsol.axisymmetric_tm0 was written from the registered cases without the engine (the coax
cascade of T1/T2, the TM0n mode matching of T3, the radial line of T4 and the TM_l0 multipoles
of T6). The gates are the registered ones (criteria 1-3). Two definitions are matched here:

- S on coaxial ports: refsol's pseudo-wave S on the port's Z0 and the engine's voltage waves
  a = V_in / sqrt(2 Z0) agree whenever both ports share one Z0, complex included (T1 lossy);
- the radial port: refsol gives the input impedance at r1 with V = -E_z d and I = 2 pi r1 H_phi;
  the engine gives S11 = -B/A of the Hankel amplitudes, so the field there is
  H_phi = A (H1^(1)(k r1) - S11 H1^(2)(k r1)), E_z = i eta A (H0^(1) - S11 H0^(2)) (exp(-i omega t)),
  and Z_in follows in closed form.
"""
import numpy as np
import pytest
from scipy.constants import c as LIGHT, epsilon_0, mu_0
from scipy.special import hankel1, hankel2

from refsol import axisymmetric_tm0 as ref

from galerkin import axisymmetric_tm0 as tm
from galerkin.axisymmetric_tm0 import solve_axisymmetric_tm0
from test_axisymmetric_tm0_solver import (A_C, B_C, GAP, LENGTH, MM, R1, R_OUT, _RADIAL, _converges, _line,
                                          _orders, _shell, _step_mesh, grid)


@pytest.mark.parametrize("eps, mu, f", [(1.0, 1.0, 30e9), (4*(1 + 0.02j), 1.0, 15e9), (1.0, 2.0, 30e9/np.sqrt(2))],
                         ids=["air", "lossy", "mu2"])
def test_t1_coax_line_against_refsol(eps, mu, f):
    exact = ref.coax_cascade(position=(A_C, B_C), length=[LENGTH], frequency=f, relative_permittivity=eps,
                             relative_permeability=mu)
    s21, s11 = [], []
    for level in range(4):
        res = solve_axisymmetric_tm0(_line(level), frequency=f, ports=("p1", "p2"), relative_permittivity=eps,
                                     relative_permeability=mu)
        s21.append(res.scattering_parameter[0, 1, 0])
        s11.append(res.scattering_parameter[0, 0, 0])
        assert abs(res.characteristic_impedance[0, 0]/exact.characteristic_impedance[0] - 1) <= 1e-12
        assert abs(res.propagation_constant[0, 0]/exact.propagation_constant[0] - 1) <= 1e-12
    _converges(s21, exact.scattering_parameter[1, 0])
    assert abs(s11[-1] - exact.scattering_parameter[0, 0]) <= 2e-3


def test_t2_slab_against_refsol():
    f = 30e9
    exact = ref.coax_cascade(position=(A_C, B_C), length=[3.5*MM, 3*MM, 3.5*MM], frequency=f,
                             relative_permittivity=[1.0, 4.0, 1.0]).scattering_parameter
    s11, s21 = [], []
    for level in range(4):
        mesh = _line(level, (0, 3.5*MM, 6.5*MM, LENGTH), lambda r, z: "slab" if 3.5*MM < z < 6.5*MM else "air")
        S = solve_axisymmetric_tm0(mesh, frequency=f, ports=("p1", "p2"),
                                   relative_permittivity={"air": 1.0, "slab": 4.0}).scattering_parameter[0]
        s11.append(S[0, 0])
        s21.append(S[1, 0])
    _converges(s11, exact[0, 0])
    _converges(s21, exact[1, 0])


@pytest.mark.slow
@pytest.mark.parametrize("f", [10e9, 50e9, 100e9])
def test_t3_coax_step_against_refsol(f):
    exact = ref.coax_step(position=(0.2*MM, 0.5*MM, 1.0*MM), frequency=f, terms=400,
                          length=(2*MM, 2*MM)).scattering_parameter
    reference = np.array([exact[0, 0], exact[1, 0], exact[1, 1]])
    values = []
    for level in range(4):
        S = solve_axisymmetric_tm0(_step_mesh(level), frequency=f, ports=("p1", "p2")).scattering_parameter[0]
        values.append(np.array([S[0, 0], S[1, 0], S[1, 1]]))
    errors = [np.max(np.abs(v - reference)) for v in values]
    assert errors[-1] <= 3e-3, errors
    diffs = [np.max(np.abs(values[i + 1] - values[i])) for i in range(3)]
    p = np.log2(diffs[-2]/diffs[-1])
    extrapolated = values[-1] + (values[-1] - values[-2])/(2**p - 1)
    assert np.max(np.abs(extrapolated - reference)) <= 5e-4, (errors, p)


def _input_impedance(s11, k, r1, d):
    """Z_in = V/I at r1 (V = -E_z d, I = 2 pi r1 H_phi) of the engine's radial-port S11, eta of vacuum."""
    eta = np.sqrt(mu_0/epsilon_0)
    h = hankel1(1, k*r1) - s11*hankel2(1, k*r1)
    e_z = 1j*eta*(hankel1(0, k*r1) - s11*hankel2(0, k*r1))
    return -e_z*d/(2*np.pi*r1*h)


def test_t4_radial_line_against_refsol():
    f = 30e9
    k = 2*np.pi*f/LIGHT
    short = ref.radial_line(position=(R1, R_OUT), thickness=GAP, frequency=f, kind="short")
    values, matched = [], []
    for level in range(4):
        mesh = grid([R1, R_OUT], [0, GAP], 0.05*MM, lambda r, z: "gap", level, _RADIAL)
        values.append(_input_impedance(solve_axisymmetric_tm0(mesh, frequency=f, ports=("in",))
                                       .scattering_parameter[0, 0, 0], k, R1, GAP)/short.input_impedance)
        res = solve_axisymmetric_tm0(mesh, frequency=f, ports=("in", "out"))
        matched.append(_input_impedance(res.scattering_parameter[0, 0, 0], k, R1, GAP))
        mode = ref.radial_line(position=(R1, R_OUT), thickness=GAP, frequency=f, kind="matched")
        # the outgoing wave's V/I at R; the engine's V = +int E_z dz is refsol's -V
        at_rim = ref.radial_line(position=(R_OUT, 2*R_OUT), thickness=GAP, frequency=f).wave_impedance
        assert abs(res.characteristic_impedance[0, 1]/(-at_rim) - 1) <= 1e-12
    _converges(values, 1.0)
    errors = [abs(z/mode.wave_impedance - 1) for z in matched]
    assert errors[-1] <= 2e-3 and _orders(errors)[-1] >= 1.8, errors


def test_t6_patch_against_refsol_multipoles():
    f = 100e9
    coefficients = {1: 1.0, 3: 0.5}

    def fields(points):
        parts = [ref.tm_multipole_fields(points, l=n, frequency=f) for n in coefficients]
        return (sum(cn*p.magnetic_field for cn, p in zip(coefficients.values(), parts)),
                sum(cn*p.electric_field for cn, p in zip(coefficients.values(), parts)))
    power = sum(cn**2*ref.tm_multipole_radiated_power(l=n, frequency=f, kind="half")
                for n, cn in coefficients.items())
    errors, radiated = [], []
    for level in range(5):
        mesh, inner = _shell(level)
        # the engine's kernel convention is exp(+i omega t): the prescribed field is the conjugate
        res = tm._solve(mesh, frequency=f, ports=(), open_boundary="sky",
                        prescribed=(inner, lambda _: lambda p: np.conj(fields(p)[1])))
        centre = mesh.nodes[mesh.triangles].mean(axis=1)
        exact = fields(centre)[0]
        weight = mesh.areas()*centre[:, 0]
        errors.append(np.sqrt(np.sum(weight*np.abs(res.magnetic_field[0, -1] - exact)**2)
                              / np.sum(weight*np.abs(exact)**2)))
        radiated.append(abs(res.radiated_power[0, -1]/power - 1))
    assert errors[-1] <= 2e-3 and _orders(errors)[-1] >= 1.8, errors
    assert radiated[-1] <= 2e-3 and _orders(radiated)[-1] >= 1.8, radiated
