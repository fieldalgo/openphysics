# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.maxwell3d.sweep_scattering_3d: the reduced-model frequency sweep.

References: the public per-frequency solvers (scattering_matrix_3d) on the same mesh, and the closed-form
transmission-line cascade of the TE10 mode through a full-cross-section dielectric slab
(beta = sqrt(eps_r k0^2 - (pi/a)^2), E and dE/dz continuous, exp(-i omega t)). The registered phase-1 cases
(m = 6, 401 frequencies) are judged in the research study; these tests use m = 3 and 41 frequencies with the
same thresholds. The timing row (M9) runs only with OPENPHYSICS_SWEEP_FULL=1.
"""
import os
import resource
import time

import numpy as np
import pytest

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.maxwell3d import ScatteringSweep3DResult, scattering_matrix_3d, sweep_scattering_3d

A, B, L = .02, .01, .04
C0 = 299792458.0
GRID = np.linspace(7.6e9, 14.9e9, 41)


def slab_guide(m, eps):
    mesh = box_mesh(A, B, L, 2 * m, m, 4 * m)
    c = mesh.nodes[mesh.tets].mean(axis=1)
    ids = ((c[:, 2] > .015) & (c[:, 2] < .025)).astype(int)
    return Mesh3D(mesh.nodes, mesh.tets, tagged_faces=mesh.tagged_faces, regions=ids, region_names=["vacuum", "slab"])


def cascade(k, layers, cutoff):
    """S11, S21 of a cascade [(length, eps_r)] for a mode with the given cutoff wavenumber."""
    beta0 = np.sqrt(k * k - cutoff * cutoff + 0j)
    e, de = 1.0 + 0j, 1j * beta0
    for length, eps in reversed(layers):
        b = np.sqrt(eps * k * k - cutoff * cutoff + 0j)
        c, s = np.cos(b * length), np.sin(b * length)
        e, de = c * e - s / b * de, b * s * e + c * de
    a, r = (e + de / (1j * beta0)) / 2, (e - de / (1j * beta0)) / 2
    return r / a, 1 / a


@pytest.mark.parametrize("eps_slab", [4.0, 4.0 + 0.2j])
def test_slab_guide_sweep_matches_direct_solves_and_is_symmetric_and_passive(eps_slab):
    mesh = slab_guide(3, eps_slab)
    kw = dict(relative_permittivity={"vacuum": 1.0, "slab": eps_slab}, port_faces=["z0", "z1"])
    sweep = sweep_scattering_3d(mesh, frequency=GRID, **kw)
    assert isinstance(sweep, ScatteringSweep3DResult) and sweep.converged
    assert sweep.relative_residual.max() <= 1e-8
    s = sweep.scattering_parameter
    direct = np.array([scattering_matrix_3d(mesh, frequency=f, **kw).scattering_parameter for f in GRID])
    print(f"samples {len(sweep.sample_frequency)}, basis {sweep.basis_size}, max |dS| {np.max(abs(s - direct)):.2e}")
    assert np.max(abs(s - direct)) <= 1e-6                                   # M1
    assert np.max(abs(s - s.transpose(0, 2, 1))) <= 1e-10                    # M2
    assert max(np.linalg.svd(x, compute_uv=False).max() for x in s) <= 1 + 1e-8   # M3 passivity
    if eps_slab == 4.0:                                                       # M3 lossless energy, M5 cascade
        power = lambda m: 1 - np.sum(abs(m) ** 2, axis=1)
        assert np.max(abs(power(s) - power(direct))) <= 1e-6
        # the slab as meshed: the z extent of the slab tetrahedra (m = 3 cells do not end at 15 and 25 mm)
        z = mesh.nodes[mesh.tets[mesh.regions == 1], 2]
        z0, z1 = z.min(), z.max()
        layers = [(z0, 1.0), (z1 - z0, 4.0), (L - z1, 1.0)]
        exact = np.array([cascade(2 * np.pi * f / C0, layers, np.pi / A) for f in GRID])
        rom = np.max(np.abs(np.stack([s[:, 0, 0], s[:, 1, 0]], axis=1) - exact))
        dire = np.max(np.abs(np.stack([direct[:, 0, 0], direct[:, 1, 0]], axis=1) - exact))
        print(f"cascade: reduced {rom:.3e}, direct {dire:.3e}")
        assert rom - dire <= 1e-6                                             # M5


def test_absorbing_end_one_port_and_evaluate():
    mesh = box_mesh(A, B, L, 6, 3, 12)
    kw = dict(relative_permittivity=1.0, port_faces=["z0"], absorbing_faces=["z1"])
    sweep = sweep_scattering_3d(mesh, frequency=GRID, **kw)
    assert sweep.scattering_parameter.shape == (41, 1, 1)
    picks = [0, 13, 29, 40]
    direct = np.array([scattering_matrix_3d(mesh, frequency=GRID[i], **kw).scattering_parameter for i in picks])
    assert np.max(abs(sweep.scattering_parameter[picks] - direct)) <= 1e-6
    np.testing.assert_array_equal(sweep.evaluate(frequency=GRID), sweep.scattering_parameter)
    between = sweep.evaluate(frequency=[8.0e9, 11.1e9])
    direct = np.array([scattering_matrix_3d(mesh, frequency=f, **kw).scattering_parameter for f in (8.0e9, 11.1e9)])
    assert np.max(abs(between - direct)) <= 1e-6
    for name in ("frequency", "scattering_parameter", "relative_residual", "sample_frequency", "greedy_residuals"):
        assert not getattr(sweep, name).flags.writeable
    with pytest.raises(ValueError):
        sweep.evaluate(frequency=15e9)


def test_iteration_limit_reports_an_unconverged_sweep():
    mesh = slab_guide(3, 4.0)
    sweep = sweep_scattering_3d(mesh, frequency=GRID, relative_permittivity={"vacuum": 1.0, "slab": 4.0},
                                port_faces=["z0", "z1"], iteration_limit=3)
    assert len(sweep.sample_frequency) == 3 and not sweep.converged
    assert sweep.relative_residual.max() > 1e-8


@pytest.mark.parametrize("change", ["two_frequencies", "outside_band", "tolerance", "tolerance_text", "limit",
                                    "limit_float", "decreasing"])
def test_bad_sweep_inputs_are_refused(change):
    mesh = box_mesh(A, B, L, 2, 1, 4)
    kw = dict(frequency=GRID, relative_permittivity=1.0, port_faces=["z0", "z1"])
    error = ValueError
    if change == "two_frequencies":
        kw["frequency"] = GRID[:2]
    elif change == "outside_band":
        kw["frequency"] = np.linspace(7e9, 14e9, 5)
    elif change == "tolerance":
        kw["relative_tolerance"] = 0.0
    elif change == "tolerance_text":
        kw["relative_tolerance"], error = "1e-8", TypeError
    elif change == "limit":
        kw["iteration_limit"] = 2
    elif change == "limit_float":
        kw["iteration_limit"], error = 10.0, TypeError
    else:
        kw["frequency"] = GRID[::-1]
    with pytest.raises(error):
        sweep_scattering_3d(mesh, **kw)


if os.environ.get("OPENPHYSICS_SWEEP_FULL") == "1":
    def test_sweep_time_against_direct_sweep_m8():
        """M9 (registered): case P, W2 at m = 8, 401 frequencies; time ratio >= 5; RSS reported."""
        mesh = slab_guide(8, 4.0)
        kw = dict(relative_permittivity={"vacuum": 1.0, "slab": 4.0}, port_faces=["z0", "z1"])
        grid = np.linspace(7.6e9, 14.9e9, 401)
        start = time.perf_counter()
        sweep = sweep_scattering_3d(mesh, frequency=grid, **kw)
        reduced = time.perf_counter() - start
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        start = time.perf_counter()
        direct = np.array([scattering_matrix_3d(mesh, frequency=f, **kw).scattering_parameter for f in grid])
        full = time.perf_counter() - start
        print(f"reduced {reduced:.1f} s, direct {full:.1f} s, ratio {full / reduced:.1f}, "
              f"max |dS| {np.max(abs(sweep.scattering_parameter - direct)):.2e}, peak RSS after reduced {rss // 1024} MiB")
        assert full / reduced >= 5
