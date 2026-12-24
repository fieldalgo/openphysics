# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Fifty-digit eigenvalues of a clamped bar of linear tetrahedra (unshipped test support).

The stiffness and mass of the mesh are assembled from its double coordinates and solved with mpmath, without any galerkin
matrix, so that they show what rounding does to the double solution of the same discrete problem. Nodes are ordered along the
bar: the matrices are banded and an L D L^T factorization is short. Its signs count the eigenvalues below any value exactly.
"""
import mpmath
import numpy as np

DIGITS = 50


def _banded(mesh, youngs_modulus, poisson_ratio, mass_density):
    """(K, M, half bandwidth): lists of {column: value} rows on the components of the nodes with x > 0, ordered along x."""
    mpf = mpmath.mpf
    young, poisson = mpf(youngs_modulus), mpf(poisson_ratio)
    shear = young / (2 * (1 + poisson))
    lame = young * poisson / ((1 + poisson) * (1 - 2 * poisson))
    order = np.lexsort(mesh.nodes.T[::-1])
    order = order[mesh.nodes[order, 0] > 0]
    place = {int(node): i for i, node in enumerate(order)}
    size = 3 * len(order)
    stiffness, mass = [{} for _ in range(size)], [{} for _ in range(size)]
    for tet in mesh.tets.tolist():
        x = [[mpf(float(c)) for c in mesh.nodes[n]] for n in tet]
        edges = mpmath.matrix([[x[a][i] - x[0][i] for i in range(3)] for a in (1, 2, 3)])
        volume, inverse = mpmath.det(edges) / 6, edges ** -1
        g = [[inverse[i, a] for i in range(3)] for a in range(3)]
        g.insert(0, [-g[0][i] - g[1][i] - g[2][i] for i in range(3)])
        for a in range(4):
            for b in range(4):
                if tet[a] not in place or tet[b] not in place:
                    continue
                dot = sum(g[a][i] * g[b][i] for i in range(3))
                for i in range(3):
                    row, base = 3 * place[tet[a]] + i, 3 * place[tet[b]]
                    for j in range(3):
                        value = volume * (lame * g[a][i] * g[b][j] + shear * g[a][j] * g[b][i] + (shear * dot if i == j else 0))
                        stiffness[row][base + j] = stiffness[row].get(base + j, 0) + value
                    value = mpf(mass_density) * volume * (2 if a == b else 1) / 20
                    mass[row][base + i] = mass[row].get(base + i, 0) + value
    band = max(row - min(entries) for row, entries in enumerate(stiffness))
    return stiffness, mass, band


def _factor(stiffness, mass, shift, band):
    """L (rows of the band) and D of K - shift M."""
    lower, diagonal = [], []
    for i, row in enumerate(stiffness):
        start = max(0, i - band)
        line = {}
        for j in range(start, i + 1):
            value = row.get(j, mpmath.mpf(0)) - shift * mass[i].get(j, 0)
            for p in range(max(start, j - band), j):
                value -= line[p] * diagonal[p] * (lower[j][p] if j < i else line[p])
            if j < i:
                line[j] = value / diagonal[j]
            else:
                diagonal.append(value)
        lower.append(line)
    return lower, diagonal


def _solve(lower, diagonal, rhs):
    x = list(rhs)
    for i, line in enumerate(lower):
        x[i] -= sum(v * x[j] for j, v in line.items())
    x = [a / d for a, d in zip(x, diagonal)]
    for i in reversed(range(len(x))):
        for j, v in lower[i].items():
            x[j] -= v * x[i]
    return x


def _times(matrix, x):
    return [sum(v * x[j] for j, v in row.items()) for row in matrix]


def lowest_eigenvalues(mesh, *, youngs_modulus, poisson_ratio, mass_density, count=4, block=8, steps=12):
    """The ``count`` lowest eigenvalues (2 pi f)^2 of the bar held at x = 0, as mpmath numbers, checked by an exact count."""
    with mpmath.workdps(DIGITS):
        k, m, band = _banded(mesh, youngs_modulus, poisson_ratio, mass_density)
        lower, diagonal = _factor(k, m, 0, band)
        rng = np.random.default_rng(1)
        basis = [[mpmath.mpf(float(v)) for v in rng.standard_normal(len(k))] for _ in range(block)]
        for _ in range(steps):
            basis = [_solve(lower, diagonal, _times(m, x)) for x in basis]
            weighted = [_times(m, x) for x in basis]
            gram = mpmath.matrix(block, block)
            energy = mpmath.matrix(block, block)
            forces = [_times(k, x) for x in basis]
            for a in range(block):
                for b in range(block):
                    gram[a, b] = mpmath.fdot(basis[a], weighted[b])
                    energy[a, b] = mpmath.fdot(basis[a], forces[b])
            inverse = mpmath.cholesky((gram + gram.T) / 2) ** -1
            reduced = inverse * energy * inverse.T
            values, turn = mpmath.eigsy((reduced + reduced.T) / 2)
            turn = inverse.T * turn
            basis = [[mpmath.fsum(turn[a, c] * basis[a][i] for a in range(block)) for i in range(len(k))] for c in range(block)]
        values = [values[i] for i in range(count)]
        for i, value in enumerate(values):
            for side, expected in ((1 - mpmath.mpf(10) ** -12, i), (1 + mpmath.mpf(10) ** -12, i + 1)):
                below = sum(d < 0 for d in _factor(k, m, value * side, band)[1])
                if below != expected:
                    raise AssertionError(f"{below} eigenvalues below {mpmath.nstr(value * side, 20)}, expected {expected}")
        return values
