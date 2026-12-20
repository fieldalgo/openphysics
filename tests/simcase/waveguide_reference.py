# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed forms of a TE10 rectangular guide, written here, independent of the solver.

Time convention exp(-i omega t): a wave travelling towards +z is exp(i beta z). In a region of relative permittivity
eps the TE10 propagation constant is beta = sqrt(eps k0^2 - (pi / a)^2), with Im beta >= 0. The transverse
electric field E_y and its z derivative are continuous at a full cross-section interface (mu_r = 1). The ports'
reference planes are the guide's ends z = 0 and z = L; S[q, d] is the TE10 amplitude leaving port q for unit
incidence at port d.
"""

import numpy as np

C0 = 299_792_458.0


def beta(eps, frequency, a):
    k0 = 2 * np.pi * frequency / C0
    b = np.sqrt(complex(eps) * k0 ** 2 - (np.pi / a) ** 2 + 0j)
    return -b if b.imag < 0 else b


def empty_guide(frequency, a, length):
    """S of an empty guide between its two ends: no reflection, exp(i beta L) transmission."""
    t = np.exp(1j * beta(1.0, frequency, a) * length)
    return np.array([[0, t], [t, 0]], dtype=complex)


def slab_guide(frequency, a, length, z1, z2, eps):
    """S of a guide holding a full cross-section slab of ``eps`` between z1 and z2 (vacuum elsewhere). The slab is
    symmetric about the guide's middle only if z1 + z2 = length; the reflection from each end is solved
    separately."""
    b0, b1 = beta(1.0, frequency, a), beta(eps, frequency, a)

    def from_start(z1, z2):
        # unknowns r, A, B, t: E = exp(i b0 z) + r exp(-i b0 z) | A exp(i b1 z) + B exp(-i b1 z) | t exp(i b0 (z - L))
        m = np.array([[np.exp(-1j * b0 * z1), -np.exp(1j * b1 * z1), -np.exp(-1j * b1 * z1), 0],
                      [-b0 * np.exp(-1j * b0 * z1), -b1 * np.exp(1j * b1 * z1), b1 * np.exp(-1j * b1 * z1), 0],
                      [0, np.exp(1j * b1 * z2), np.exp(-1j * b1 * z2), -np.exp(1j * b0 * (z2 - length))],
                      [0, b1 * np.exp(1j * b1 * z2), -b1 * np.exp(-1j * b1 * z2), -b0 * np.exp(1j * b0 * (z2 - length))]])
        rhs = np.array([-np.exp(1j * b0 * z1), -b0 * np.exp(1j * b0 * z1), 0, 0])
        r, _a, _b, t = np.linalg.solve(m, rhs)
        return r, t
    r1, t = from_start(z1, z2)
    r2, _t = from_start(length - z2, length - z1)
    return np.array([[r1, t], [t, r2]], dtype=complex)


def lost_power_fraction(s):
    """1 - sum_q |S[q, d]|^2 per driven port d (a column of S)."""
    s = np.asarray(s)
    return 1.0 - np.sum(np.abs(s) ** 2, axis=0)
