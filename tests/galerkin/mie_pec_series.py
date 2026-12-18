# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Mie series of a perfectly conducting sphere (Bohren & Huffman, exp(-i omega t)), SciPy only.

Incident field x_hat exp(i k z) (amplitude 1 V/m). With psi_n(x) = x j_n(x), xi_n(x) = x h_n^(1)(x):
a_n = psi_n'(x) / xi_n'(x), b_n = psi_n(x) / xi_n(x) (the m -> infinity limit of BH 4.53), and

    S1 = sum (2n+1)/(n(n+1)) (a_n pi_n + b_n tau_n),   S2 = sum (2n+1)/(n(n+1)) (a_n tau_n + b_n pi_n),
    E_s -> exp(ikr)/(-ikr) [cos(phi) S2 theta_hat - sin(phi) S1 phi_hat],
    sigma_sca = (2 pi / k^2) sum (2n+1)(|a_n|^2 + |b_n|^2).

Truncated at n = 20 (x = 1: the last terms are below 1e-30). Compared with stored miepython 3.4.0 values in
test_reference_mie_pec.py.
"""
import numpy as np
from scipy.special import spherical_jn, spherical_yn

TERMS = 20


def coefficients(x, terms=TERMS):
    n = np.arange(1, terms + 1)
    j, dj = spherical_jn(n, x), spherical_jn(n, x, derivative=True)
    y, dy = spherical_yn(n, x), spherical_yn(n, x, derivative=True)
    h, dh = j + 1j * y, dj + 1j * dy
    psi, dpsi = x * j, j + x * dj
    xi, dxi = x * h, h + x * dh
    return dpsi / dxi, psi / xi


def amplitudes(x, mu, terms=TERMS):
    """S1, S2 at cos(theta) = mu (Bohren & Huffman normalization)."""
    mu = np.asarray(mu, float)
    a, b = coefficients(x, terms)
    pi_prev, pi_n = np.zeros_like(mu), np.ones_like(mu)
    s1 = np.zeros(mu.shape, dtype=complex)
    s2 = np.zeros(mu.shape, dtype=complex)
    for n in range(1, terms + 1):
        tau = n * mu * pi_n - (n + 1) * pi_prev
        f = (2 * n + 1) / (n * (n + 1))
        s1 += f * (a[n - 1] * pi_n + b[n - 1] * tau)
        s2 += f * (a[n - 1] * tau + b[n - 1] * pi_n)
        pi_prev, pi_n = pi_n, ((2 * n + 1) * mu * pi_n - (n + 1) * pi_prev) / n
    return s1, s2


def scattering_efficiency(x, terms=TERMS):
    a, b = coefficients(x, terms)
    n = np.arange(1, terms + 1)
    return float(2.0 / x ** 2 * np.sum((2 * n + 1) * (np.abs(a) ** 2 + np.abs(b) ** 2)))


def far_field(k, radius, directions):
    """F = lim r exp(-ikr) E_s (N, 3) V of the incident field x_hat exp(ikz) of 1 V/m."""
    d = np.asarray(directions, float)
    theta = np.arccos(np.clip(d[:, 2], -1.0, 1.0))
    phi = np.arctan2(d[:, 1], d[:, 0])
    s1, s2 = amplitudes(k * radius, np.cos(theta))
    t_hat = np.stack([np.cos(theta) * np.cos(phi), np.cos(theta) * np.sin(phi), -np.sin(theta)], axis=1)
    p_hat = np.stack([-np.sin(phi), np.cos(phi), np.zeros_like(phi)], axis=1)
    return (1j / k) * (np.cos(phi)[:, None] * s2[:, None] * t_hat - np.sin(phi)[:, None] * s1[:, None] * p_hat)
