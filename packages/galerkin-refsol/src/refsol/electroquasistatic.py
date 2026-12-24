# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Closed-form electroquasistatics: conduction and polarization together, no magnetic induction.

- the admittance per area of any number of lossy layers in series, and of two concentric lossy shells;
- the response of two layers (Maxwell-Wagner) or two concentric shells to a voltage step from rest;
- a lossy sphere centred in a lossy ball whose surface is held at ``-E0 z``, at one frequency and after a step.

SI throughout, keyword-only registry names; a str for a quantity raises TypeError. Complex values follow
exp(-i omega t): a material's complex conductivity is ``kappa = sigma - i omega eps0 eps_r``, so an admittance is
``Y = G - i omega C``.

Each step response has one relaxation, because one interface stores the free charge. With ``C_k`` and ``G_k`` the
capacitance and conductance of each part, the potential of the interface starts at the capacitive divider, ends at
the resistive one and relaxes with ``tau = (C_1 + C_2)/(G_1 + G_2)``.
"""

from __future__ import annotations

import numpy as np
from scipy.constants import epsilon_0

from ._checks import pair, refuse_text

__all__ = ["layered_plate_admittance", "two_shell_admittance", "two_layer_plate_step", "two_shell_step",
           "sphere_in_ball_potential", "sphere_in_ball_step"]


def _kappa(relative_permittivity, electrical_conductivity, frequency):
    return (np.asarray(electrical_conductivity, dtype=float)
            - 2j * np.pi * frequency * epsilon_0 * np.asarray(relative_permittivity))


def layered_plate_admittance(*, thickness, relative_permittivity, electrical_conductivity, frequency):
    """Admittance per area (S/m^2) of layers in series between plates: ``1 / sum(h_k / kappa_k)``."""
    refuse_text(thickness=thickness, relative_permittivity=relative_permittivity,
                electrical_conductivity=electrical_conductivity, frequency=frequency)
    return complex(1.0 / np.sum(np.asarray(thickness, dtype=float)
                                / _kappa(relative_permittivity, electrical_conductivity, frequency)))


def _shell_factors(position):
    a, b, c = (float(x) for x in position)
    if not 0.0 < a < b < c:
        raise ValueError("position must be the radii (a, b, c) with 0 < a < b < c")
    return 4.0 * np.pi * np.array([a * b / (b - a), b * c / (c - b)])


def two_shell_admittance(*, position, relative_permittivity, electrical_conductivity, frequency):
    """Admittance (S) between spheres of radii a and c with one material in (a, b) and another in (b, c)."""
    refuse_text(position=position, relative_permittivity=relative_permittivity,
                electrical_conductivity=electrical_conductivity, frequency=frequency)
    parts = _shell_factors(position) * _kappa(relative_permittivity, electrical_conductivity, frequency)
    return complex(1.0 / np.sum(1.0 / parts))


def _series_step(factors, relative_permittivity, electrical_conductivity, electric_potential, time):
    """(interface potential, free charge on the interface, charge delivered by the driven electrode)."""
    C1, C2 = epsilon_0 * factors * np.array(pair(relative_permittivity, "relative_permittivity"))
    G1, G2 = factors * np.array(pair(electrical_conductivity, "electrical_conductivity"))
    t, volts = np.asarray(time, dtype=float), electric_potential
    start, rate = volts * C1 / (C1 + C2), (G1 + G2) / (C1 + C2)
    end = volts * G1 / (G1 + G2)
    middle = end + (start - end) * np.exp(-rate * t)
    interface = (C1 + C2) * middle - C1 * volts
    # delivered = C1 (V - U) + int G1 (V - U) dt, with U the interface potential
    integral = (volts - end) * t - (start - end) * (-np.expm1(-rate * t)) / rate
    return middle, interface, C1 * (volts - middle) + G1 * integral


def two_layer_plate_step(*, thickness, relative_permittivity, electrical_conductivity, electric_potential, time):
    """Two layers after the plate of layer 1 steps to ``electric_potential`` at t = 0, the other plate at 0 V.

    Returns (interface potential in V, interface free charge in C/m^2, charge delivered by the driven plate in
    C/m^2) at ``time`` (s, >= 0), from an uncharged start.
    """
    refuse_text(thickness=thickness, relative_permittivity=relative_permittivity,
                electrical_conductivity=electrical_conductivity, electric_potential=electric_potential, time=time)
    return _series_step(1.0 / np.array(pair(thickness, "thickness")), relative_permittivity, electrical_conductivity,
                        electric_potential, time)


def two_shell_step(*, position, relative_permittivity, electrical_conductivity, electric_potential, time):
    """As ``two_layer_plate_step`` for concentric shells of radii (a, b, c), the inner sphere driven: charges in C."""
    refuse_text(position=position, relative_permittivity=relative_permittivity,
                electrical_conductivity=electrical_conductivity, electric_potential=electric_potential, time=time)
    return _series_step(_shell_factors(position), relative_permittivity, electrical_conductivity,
                        electric_potential, time)


def _sphere_field(position, radius, electric_field, dipole):
    """The potential of the uniform field plus the dipole ``dipole`` (relative to E0), inside and outside."""
    a, R = radius
    r = np.linalg.norm(position, axis=-1)
    z = position[..., -1]
    q = (a / R) ** 3
    with np.errstate(divide="ignore", invalid="ignore"):
        outside = 1.0 - q * dipole + dipole * np.where(r > 0, a / r, 0.0) ** 3
    return -electric_field * z * np.where(r <= a, 1.0 + (1.0 - q) * dipole, outside)


def _radii(radius):
    a, R = pair(radius, "radius")
    if not 0.0 < a < R:
        raise ValueError("radius must be the sphere and ball radii (a, R) with 0 < a < R")
    return a, R


def sphere_in_ball_potential(*, position, radius, relative_permittivity, electrical_conductivity, electric_field,
                             frequency):
    """Potential (V) at ``position`` (..., 2) = (r, z) or (..., 3), a sphere in a ball held at ``-E0 z``.

    ``radius`` is (a, R); materials are (sphere, surroundings). With ``q = (a/R)^3`` the potential is
    ``-E0 z (1 + (1 - q) x)`` inside and ``-E0 z (1 - q x + x a^3/r^3)`` outside, where
    ``x = (kappa_o - kappa_i) / (kappa_i (1 - q) + kappa_o (2 + q))``.
    """
    refuse_text(position=position, radius=radius, relative_permittivity=relative_permittivity,
                electrical_conductivity=electrical_conductivity, electric_field=electric_field, frequency=frequency)
    a, R = _radii(radius)
    q = (a / R) ** 3
    inner, outer = _kappa(relative_permittivity, electrical_conductivity, frequency)
    dipole = (outer - inner) / (inner * (1.0 - q) + outer * (2.0 + q))
    return _sphere_field(np.asarray(position, dtype=float), (a, R), electric_field, dipole)


def sphere_in_ball_step(*, position, radius, relative_permittivity, electrical_conductivity, electric_field, time):
    """As ``sphere_in_ball_potential`` after the surface field steps from 0 to E0 at t = 0, uncharged before.

    ``time`` is one instant (s, >= 0). The relaxation time is
    ``eps0 (eps_i (1 - q) + eps_o (2 + q)) / (sigma_i (1 - q) + sigma_o (2 + q))``.
    """
    refuse_text(position=position, radius=radius, relative_permittivity=relative_permittivity,
                electrical_conductivity=electrical_conductivity, electric_field=electric_field, time=time)
    a, R = _radii(radius)
    q = (a / R) ** 3
    eps_i, eps_o = pair(relative_permittivity, "relative_permittivity")
    sigma_i, sigma_o = pair(electrical_conductivity, "electrical_conductivity")
    capacitive = eps_i * (1.0 - q) + eps_o * (2.0 + q)
    resistive = sigma_i * (1.0 - q) + sigma_o * (2.0 + q)
    end = (sigma_o - sigma_i) / resistive
    dipole = end + ((eps_o - eps_i) / capacitive - end) * np.exp(-resistive * time / (epsilon_0 * capacitive))
    return _sphere_field(np.asarray(position, dtype=float), (a, R), electric_field, dipole)
