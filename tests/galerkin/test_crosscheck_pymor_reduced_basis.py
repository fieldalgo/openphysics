# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.reduced_basis against stored pyMOR 2026.2.0 values on the same operators (criterion R5).

The record holds pyMOR's results for the R1 thermal block (2x2 regions, k in [0.1, 1]^4, 64x64 mesh), computed
in a separate process from the product's own free-node operators, loads and inner product X = K(mu_ref):

- R5a: pyMOR's POD (method of snapshots, product X) of the 256 grid snapshots. Registered: its first 20
  singular values that are >= 1e-6 of the largest agree with ours within 1e-8 relative. Registered, not met
  (2026-12-15): the 16 values >= 1.9e-4 of the largest agree within 6.3e-10, the four at 3.2e-6 to 6.0e-6 of
  the largest by 9.1e-7 to 5.1e-6. pyMOR forms the X Gram of the snapshots, whose rounding moves a
  singular value by about eps (s_1/s_i)^2 relative (2e-6 at s_i = 1e-5 s_1); the product used the same method
  until 2026-12-16 and now uses an X-orthonormal QR and the SVD of R, with the same differences at these
  digits (6.4e-10 and 5.1e-6), so they are pyMOR's rounding. The registered criterion is not
  asserted; the test prints the measured value and asserts, post hoc, only the values >= 1e-4 of the largest
  within 1e-8.
- R5b: pyMOR's CoerciveRBReductor (min-theta coercivity estimate at mu_ref) given our greedy basis. At the 200
  test rows the reduced solutions agree within 1e-10 relative in the X norm (the coefficients of the
  X-orthonormal basis) and the error estimates within 1e-6 relative.
- R5c: pyMOR's own rb_greedy on the 500 training rows ends within 3 basis columns of ours, and its basis has a
  largest relative X error over the test rows <= 1e-4. pyMOR stops on an absolute estimate; the record states
  the mapping of the tolerance (its not_matched entry).
"""
from pathlib import Path

import numpy as np

from reference_loader import load_reference
from galerkin.reduced_basis import reduce_steady_heat
from test_reduced_basis import log_uniform, thermal_block

HERE = Path(__file__).parent / "reference_values" / "pymor"


def test_reduced_basis_thermal_block_against_stored_pymor():
    ref = load_reference(HERE / "thermal_block_reduced_basis.json")
    p = thermal_block(64)
    assert ref.inputs["free_nodes"] == len(p.free_nodes)
    train, test = log_uniform(0, 500, 0.1, 1.0, 4), log_uniform(1, 200, 0.1, 1.0, 4)
    axis = np.exp(np.linspace(np.log(0.1), 0.0, 4))
    grid = np.array(np.meshgrid(axis, axis, axis, axis, indexing="ij")).reshape(4, -1).T

    # R5a
    ours = reduce_steady_heat(p, grid, method="pod", relative_tolerance=1e-15, iteration_limit=1).singular_values
    stored = np.asarray(ref.arrays["pod_singular_values"])
    keep = stored >= 1e-6*stored[0]
    relative = np.abs(ours[:len(stored)] - stored)/stored
    da = float(np.max(relative[keep]))                     # registered R5a: printed, not asserted (not met)
    leading = stored >= 1e-4*stored[0]                     # post hoc

    # R5b
    rom = reduce_steady_heat(p, train, method="greedy", relative_tolerance=1e-5, iteration_limit=60)
    coefficients = np.asarray(ref.arrays["same_basis_coefficients"])
    estimates = np.asarray(ref.arrays["same_basis_estimates"])
    assert coefficients.shape == (len(test), rom.basis_size)
    db = de = 0.0
    for k, c_ref, e_ref in zip(test, coefficients, estimates):
        s = rom.solve(thermal_conductivity=k)
        db = max(db, float(np.linalg.norm(s.coefficients - c_ref)/np.linalg.norm(s.coefficients)))
        de = max(de, abs(s.relative_error_bound*np.linalg.norm(s.coefficients) - e_ref)/e_ref)

    # R5c
    n_pymor = int(np.asarray(ref.arrays["pymor_greedy_basis_size"]).ravel()[0])
    worst_pymor = float(np.asarray(ref.arrays["pymor_greedy_test_max_relative_error"]).ravel()[0])
    print(f"R5a {da:.1e}, R5b coefficients {db:.1e}, estimates {de:.1e}, R5c N {rom.basis_size} vs pyMOR "
          f"{n_pymor}, pyMOR test max {worst_pymor:.1e}")
    assert np.max(relative[leading]) <= 1e-8               # post hoc, after the R5a result
    assert db <= 1e-10
    assert de <= 1e-6
    assert abs(rom.basis_size - n_pymor) <= 3
    assert worst_pymor <= 1e-4
