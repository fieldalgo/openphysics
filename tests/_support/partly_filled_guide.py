# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A dielectric over a part of a rectangular guide's width and all its height, by mode matching: E_y(x, z) in sine terms
over the width, exact along the guide. Independent of the finite-element code."""
import numpy as np


def partly_filled_guide(width, k0, permittivity, start, stop, before, length, after, *, first_order_ports=False, terms=60):
    """Mode amplitudes (2, terms) at the two ports for TE10 incident at the first; [0, 0] is S11 and [1, 0] is S21.

    The ports absorb each mode with its own constant, or all of them with that of TE10 (``first_order_ports``), as the
    finite-element port condition does."""
    m = np.arange(1, terms + 1) * np.pi / width

    def overlap(k):
        flat = np.abs(k) < 1e-9 / width
        return np.where(flat, stop - start, (np.sin(k * stop) - np.sin(k * start)) / np.where(flat, 1.0, k))
    share = (overlap(m[:, None] - m[None]) - overlap(m[:, None] + m[None])) / width
    square = k0 ** 2 * (np.eye(terms) + (permittivity - 1.0) * share) - np.diag(m ** 2)
    q, v = np.linalg.eig(square.astype(complex))
    q = np.sqrt(q)
    q = np.where(q.imag < 0, -q, q)
    beta = np.sqrt(k0 ** 2 - m ** 2 + 0j)
    port = np.full(terms, beta[0]) if first_order_ports else beta
    one, none, d = np.eye(terms), np.zeros((terms, terms)), np.diag
    x, p, r = np.exp(1j * q * length), np.exp(1j * beta * before), np.exp(1j * beta * after)
    # up and down in the first part, up and down in the slab, up and down in the last part
    system = np.block([[d(beta + port), d((port - beta) * p), none, none, none, none],
                       [d(p), one, -v, -v * x, none, none],
                       [d(beta * p), -d(beta), -v * q, v * q * x, none, none],
                       [none, none, v * x, v, -one, -d(r)],
                       [none, none, v * q * x, -v * q, -d(beta), d(beta * r)],
                       [none, none, none, none, d((beta - port) * r), -d(beta + port)]])
    load = np.zeros(6 * terms, dtype=complex)
    load[0] = 2.0 * beta[0]
    up, down, _, _, up_last, down_last = np.linalg.solve(system, load).reshape(6, terms)
    first = up + down * p
    first[0] -= 1.0
    return np.array([first, up_last * r + down_last])
