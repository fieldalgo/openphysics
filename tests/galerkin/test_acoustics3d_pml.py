# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cartesian box PML for galerkin.acoustics3d: references fixed before the PML code (registration v3).

This commit holds only what must exist before the PML code: the registered settings and mesh hashes,
the closed forms of cases (a) and (c), and criterion (d), the bit-unchanged record of the code without
a PML, taken from the base commit with OMP_NUM_THREADS = OPENBLAS_NUM_THREADS = MKL_NUM_THREADS = 1 on
Linux x86_64, CPython 3.12. (d) compares, with ==, the SHA-256 of the tube pressure arrays (P1 N = 20,
P2 N = 10, Z = rho c) and of the stiffness and mass matrices the mode solver assembles on the box meshes
(P1 and P2, s = 2; CSR data, int64 indices and int64 indptr). The mode frequencies themselves are not
compared bitwise: the eigensolver starts from a random vector (revision 1 of the registration).
"""
import hashlib

import numpy as np
import pytest

from galerkin import acoustics3d as ac
from galerkin.mesh3d import box_mesh
from test_acoustics3d import (C, K_TUBE, LX, LY, LZ, RHO, RHO_C, V0, canonical_sha256, space,
                              tube_solve)

# ---------------------------------------------------------------- registered settings

TUBE_X, PML_D, SIDE_D = 1.0, 0.25, 0.05                  # physical tube x in [0, 1], end layer to 1.25
SIGMA_END = 3 * C * np.log(100.0) / (2 * PML_D)          # |R_c| = exp(-2 sigma_max d / (3 c)) = 1e-2
SIGMA_SIDE = 3 * C * np.log(100.0) / (2 * SIDE_D)
R_C = 1e-2
FREQUENCIES_A = (343.0, 686.0)
FREQUENCY_C = 343.0
LEVELS = {1: (2, 4, 8), 2: (1, 2, 4)}

HASHES = {"a": {1: "e7d031eb556b4e9f2c1aa28d53d1ab459f8939d68c6cabdc1cd430b20c6b2179",
                2: "87aa6482984f92c5199a52eb3da725b800bb19d548133bf5cf84ace270470901",
                4: "e671510126cfdb0bbf4b7df1023b3bd4e9ee0df1bbf27b1ac0ef1abe4f308201",
                8: "15a5bf6f27c9eff67d6ddbb7037e32a4600e1443639e94f6049267127f85163a"},
          "c": {1: "a403b22ae5d714ad7fc397d2cc2f0ebd717cc51d84734c0329d4bbdca158e277",
                2: "b2b88779cf2c0e8374fbd5c9f11ec27e698002c2c1bcd2fd98757c75e53bd9c6",
                4: "b69c4cda62bdcd54311f6c69c0f5472dca4dad77f8e0d9bcf4508a55c9134e00",
                8: "44b73deeae1d1bd86e0afdfe0a2cbd2be35c7a19fd68e77c84ce238617bb4bf8"}}


def pml_mesh(case, m):
    side, n = (0.1, 2) if case == "a" else (0.15, 3)
    return box_mesh(TUBE_X + PML_D, side, side, 25 * m, n * m, n * m)


# ---------------------------------------------------------------- closed forms

def stretched_x(x, omega):
    """X(x) = x + (i/omega) int_1^x sigma, sigma = sigma_max ((x - 1)/d)^2 beyond x = 1."""
    x = np.asarray(x, dtype=float)
    xi = np.clip(x - TUBE_X, 0.0, None)
    return x + 1j / omega * SIGMA_END * xi ** 3 / (3 * PML_D ** 2)


def tube_amplitudes(f):
    """A, B of p = A e^{ikX} + B e^{-ikX}: velocity v0 into the tube at x = 0, rigid wall at x = 1.25.

    At x = 0 (outward normal -x, v_n = -v0): dp/dx = i omega rho v0, so A - B = rho c v0. At the wall,
    dp/dX = 0 at X_L = X(1.25): B = A e^{2 i k X_L}.
    """
    omega = 2 * np.pi * f
    k = omega / C
    xl = stretched_x(TUBE_X + PML_D, omega)
    a = RHO_C * V0 / (1 - np.exp(2j * k * xl))
    return a, a * np.exp(2j * k * xl)


def tube_pressure(x, f):
    """The continuous PML solution, also inside the side and corner layers of case (c)."""
    omega = 2 * np.pi * f
    k = omega / C
    a, b = tube_amplitudes(f)
    xs = stretched_x(x, omega)
    return a * np.exp(1j * k * xs) + b * np.exp(-1j * k * xs)


@pytest.mark.parametrize("f", sorted({*FREQUENCIES_A, FREQUENCY_C}))
def test_closed_form_satisfies_its_conditions(f):
    omega = 2 * np.pi * f
    k = omega / C
    a, b = tube_amplitudes(f)
    assert a - b == pytest.approx(RHO_C * V0, rel=1e-13, abs=0)
    assert abs(b) / abs(a) == pytest.approx(R_C, rel=1e-12, abs=0)          # |R_c| = 1e-2
    xl = stretched_x(TUBE_X + PML_D, omega)
    assert abs(a * np.exp(1j * k * xl) - b * np.exp(-1j * k * xl)) <= 1e-12 * abs(a)   # dp/dX = 0
    x = np.linspace(0.0, TUBE_X, 11)
    p = tube_pressure(x, f)                                                  # no stretching in [0, 1]
    assert np.allclose(p, a * np.exp(1j * k * x) + b * np.exp(-1j * k * x), rtol=1e-14, atol=0)


# ---------------------------------------------------------------- mesh hashes

@pytest.mark.parametrize("case,m", [(c, m) for c in ("a", "c") for m in (1, 2, 4)])
def test_registered_mesh_hashes(case, m):
    assert canonical_sha256(pml_mesh(case, m)) == HASHES[case][m]


@pytest.mark.slow
@pytest.mark.parametrize("case", ["a", "c"])
def test_registered_mesh_hashes_finest(case):
    assert canonical_sha256(pml_mesh(case, 8)) == HASHES[case][8]


# ---------------------------------------------------------------- (d) bit-unchanged without a PML

TUBE_SHA = {1: "11cdbdab93a19bc91bb460e7ae68cb39f6fe5b8cf97aa185e15b6c96fa96a01d",
            2: "ff46f11b67bae69cc5b38ee7268535e57bf55976706d10f4046a7dbde2dd6896"}
MATRIX_SHA = {1: ("0eb6f254dee9b1a7e74fa7cbe18d1b1ad893f50c5289d901258b77f9a99d79b3",
                  "e646e0f603da786ae3276bbf66b9c348a82da051b3885fb9ea026d04976a0849"),
              2: ("9786b44ff7590a85eec51385ab83a7b365de5a89557e7c966641b0de80a1d9bc",
                  "496ca681f5c543eccbf02ef7c7cf269fb504419b85eb6e2de86b2f18ff237ec1")}


def csr_sha256(matrix):
    m = matrix.tocsr()
    return hashlib.sha256(m.data.tobytes() + m.indices.astype(np.int64).tobytes()
                          + m.indptr.astype(np.int64).tobytes()).hexdigest()


@pytest.mark.parametrize("order,n", [(1, 20), (2, 10)])
def test_d_tube_pressure_bit_unchanged(order, n):
    _, p = tube_solve(n, order, K_TUBE, RHO_C)
    assert hashlib.sha256(np.ascontiguousarray(p).tobytes()).hexdigest() == TUBE_SHA[order]


@pytest.mark.parametrize("order,cells", [(1, (10, 8, 6)), (2, (5, 4, 3))])
def test_d_mode_matrices_bit_unchanged(order, cells):
    mesh = space(box_mesh(LX, LY, LZ, *(c * 2 for c in cells)), order)
    linear, quad, _ = ac._space(mesh)
    rho, c = ac._material(linear, RHO, C)
    stiffness, mass = ac._matrices(linear, quad, rho, c)
    assert (csr_sha256(stiffness), csr_sha256(mass)) == MATRIX_SHA[order]
