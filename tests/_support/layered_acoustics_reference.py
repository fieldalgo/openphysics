# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""References for galerkin.layered_acoustics, written apart from it: transfer matrices at an angle, and a second route to the bulk-reacting
strip that uses no modes. exp(-i omega t), SI units."""
import numpy as np
from scipy.special import hankel1

RHO, C = 1.2043, 343.2
Z0 = RHO * C
ETA, KAPPA, CP, T0 = 1.814e-5, 0.02587, 1006.0, 293.15


def pores(f, porosity, resistivity, tortuosity, viscous, thermal, frame=None):
    """(density, bulk modulus) of Johnson, Champoux and Allard, with a limp frame if its density is given."""
    w, g = 2 * np.pi * f, 1 + C ** 2 / (CP * T0)
    rho = RHO * tortuosity / porosity * (1 + 1j * resistivity * porosity / (w * RHO * tortuosity) * np.sqrt(
        1 - 4j * tortuosity ** 2 * ETA * RHO * w / (resistivity * viscous * porosity) ** 2))
    k0, prandtl = porosity * thermal ** 2 / 8, ETA * CP / KAPPA
    a = 1 + 1j * porosity * ETA / (w * prandtl * RHO * k0) * np.sqrt(1 - 4j * k0 ** 2 * prandtl * RHO * w / (ETA * porosity ** 2 * thermal ** 2))
    if frame:
        total = frame + porosity * RHO
        rho = (total * rho - RHO ** 2) / (total + rho - 2 * RHO)
    return rho, RHO * C ** 2 / porosity / (g - (g - 1) / a)


FOAM, WOOL = (0.9996, 18709.0, 1.001, 70.93e-6, 159.07e-6), (0.98, 10000.0, 1.05, 100e-6, 200e-6, 30.0)
GAS = (RHO, RHO * C ** 2)


def layer(f, fluid, thickness, kt):
    (rho, bulk), w = fluid, 2 * np.pi * f
    q = np.sqrt(w ** 2 * rho / bulk - kt ** 2 + 0j)
    z = w * rho / q
    return np.array([[np.cos(q * thickness), -1j * z * np.sin(q * thickness)], [-1j * np.sin(q * thickness) / z, np.cos(q * thickness)]])


def sheet(z):
    return np.array([[1, z], [0, 1]], dtype=complex)


def absorption(matrix, angle):
    """On a hard wall."""
    z = matrix[0, 0] / matrix[1, 0]
    return 1 - abs((z - Z0 / np.cos(angle)) / (z + Z0 / np.cos(angle))) ** 2


def transmission_loss(matrix, angle):
    z = Z0 / np.cos(angle)
    return 20 * np.log10(abs(matrix[0, 0] + matrix[0, 1] / z + z * matrix[1, 0] + matrix[1, 1]) / 2)


def strip_without_modes(f, width, angle, fluid, thickness, cells):
    """Absorption of a layer of ``fluid`` on a hard wall with a rigid rim, flush in a baffle, over the incident power. Outside: the
    integral equation on ``cells`` equal cells, the logarithm integrated exactly. Inside: second differences along the face (rigid ends) and, at
    right angles to it, the layer's own cotangent as a function of that matrix, by its power series in a doubling of the depth."""
    (rho, bulk), w, k, h = fluid, 2 * np.pi * f, 2 * np.pi * f / C, width / cells
    x = (np.arange(cells) + 0.5) * h
    off = np.abs(x[:, None] - x)
    smooth = 0.5j * hankel1(0, k * np.where(off == 0, 1.0, off)) + np.log(np.where(off == 0, 1.0, off)) / np.pi
    np.fill_diagonal(smooth, 0.5j - (np.log(k / 2) + np.euler_gamma) / np.pi)

    def antiderivative(t):
        return np.where(t == 0, 0.0, t * np.log(np.where(t == 0, 1.0, np.abs(t))) - t)
    edge = x - h / 2
    log = antiderivative(edge + h - x[:, None]) - antiderivative(edge - x[:, None])
    radiation = -1j * w * RHO * (smooth * h - log / np.pi)
    second = (np.diag(np.full(cells, -2.0)) + np.diag(np.ones(cells - 1), 1) + np.diag(np.ones(cells - 1), -1)) / h ** 2
    second[0, 0] = second[-1, -1] = -1 / h ** 2
    square = w ** 2 * rho / bulk * np.eye(cells) + second                   # q^2 as a matrix
    # c = cos(q t), s = sin(q t)/q for a thin slice, then cos 2x = 2 c^2 - 1 and sin 2x / q = 2 s c
    halvings = int(np.ceil(np.log2(thickness * np.sqrt(np.abs(square).sum(axis=1).max())))) + 2
    t = thickness / 2 ** halvings
    a = square * t ** 2
    one, cos, sin = np.eye(cells), 0, 0
    term = one.astype(complex)
    for j in range(8):
        cos, sin = cos + term, sin + term / (2 * j + 1) * t
        term = -term @ a / ((2 * j + 1) * (2 * j + 2))
    for _ in range(halvings):
        cos, sin = 2 * cos @ cos - one, 2 * sin @ cos
        # what enters is a ratio: a common scale keeps the evanescent parts finite
    admittance = -1j / (w * rho) * np.linalg.solve(cos.T, (square @ sin).T).T            # v = Y p
    p = np.linalg.solve(one + radiation @ admittance, 2 * np.exp(1j * k * np.sin(angle) * x))
    return 0.5 * h * np.real(p.conj() @ (admittance @ p)) / (width * np.cos(angle) / (2 * Z0))
