# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D magnetostatics with solver="hx-pcg" after the projected iteration and the rounding floor of the
residual projection: the pre-registered gates that were met, and the injection checks of the floor
(fixed before results).

Gates against the direct solve on the same mesh, as in test_magnetostatics3d_hx_series.py: (a)
max |B_hx - B_direct| <= 1e-10 max |B_direct|; (b) linkage and energy inductances within 1e-10; (c) the
path is "hx-pcg" with at least one accepted correction. Met on all 19 registered meshes (H1, H2, H3
observed before the fix, H4 made only for the judged runs); the records are in the documentation. This
file runs a subset. Mesh SHA-256 (nodes <f8 then tetrahedra <i8) pins each mesh to the judged one.

Injection checks of the floor (T1 toroid in the Kuhn box with all walls, n = 14): (i) a range residual
with a kernel part whose measure is ten times the acceptance target is not accepted; (ii) one
projection pass brings it below the target; (iii) with no projection passes the solve falls back to
the direct path, so the floor alone never accepts an unprojected residual.
"""
from pathlib import Path

import numpy as np
import pytest

import galerkin._curl_iterate as curl_iterate
from galerkin import _spd_solve
from galerkin.magnetostatics3d import curl_current_density, solve_magnetostatics_3d
from magnetostatics3d_cases import (BOX_WALLS, disk_layer_mesh, mesh_sha256, solenoid_mesh,
                                    solenoid_winding_field, toroid_field, toroid_mesh)
from platform_values import registered_mesh3d

pytest.importorskip("pyamg")

G4 = dict(a=0.04, a_c=0.05, b_c=0.065, r_o=0.11, n=1000.0)


def _g4(s):
    g = G4
    mesh = disk_layer_mesh((g["a"], g["a_c"], g["b_c"], g["r_o"]), ("core", "gap", "winding", "outer"),
                           g["a"], g["a"] / 16 * s, 0.005 * s, g["a"] / 4)
    J = curl_current_density(mesh, lambda p: solenoid_winding_field(p, n=g["n"], a_c=g["a_c"], b_c=g["b_c"]))
    return mesh, J


def _compare(mesh, J, walls, sha):
    assert mesh_sha256(mesh) == sha
    d = solve_magnetostatics_3d(mesh, current_density=J, flux_walls=walls)
    h = solve_magnetostatics_3d(mesh, current_density=J, flux_walls=walls, solver="hx-pcg")
    assert h.solver_info["path"] == "hx-pcg", h.solver_info
    assert h.solver_info["corrections"] >= 1
    dB = abs(h.magnetic_flux_density - d.magnetic_flux_density).max() / abs(d.magnetic_flux_density).max()
    assert dB <= 1e-10
    assert abs(h.source_work / d.source_work - 1) <= 1e-10
    assert abs(h.magnetic_energy / d.magnetic_energy - 1) <= 1e-10


def test_h2_solenoid_without_walls_s1(record_property):
    """Fell back to the direct solve before the fix (stage 1). Judged: dB 1.2e-12, 67 iterations.

    Pinned on Linux by its hash. On macOS and Windows the judged S1 mesh is read from
    ``platform_values/solenoid_s1.npz`` (asserted to hash to the same pin), so the solvers run on the Linux
    mesh there, not that platform's Gmsh path, whose counts are recorded, not asserted."""
    sha = "0acda3ed90f0f6f7bfe009344096fe8ea2ceb8c8f72a2d9c633fb10712378d59"
    mesh = registered_mesh3d(lambda: solenoid_mesh(1.0), sha,
                             Path(__file__).parent / "platform_values" / "solenoid_s1.npz", record_property, "s1")
    _compare(mesh, curl_current_density(mesh, solenoid_winding_field), [], sha)


def test_h3c_toroid_without_walls_n18():
    """Judged: dB 2.2e-13, 55 iterations."""
    mesh = toroid_mesh(18)
    _compare(mesh, curl_current_density(mesh, toroid_field), [],
             "5a66075b13f2f50ad6f815235e90ba63f824461860458402027f8058c943f97f")


@pytest.mark.slow
def test_h3c_toroid_without_walls_n24():
    """The mesh that motivated the floor (fell back under the projected iteration alone). Judged:
    dB 4.4e-13, 61 iterations."""
    mesh = toroid_mesh(24)
    _compare(mesh, curl_current_density(mesh, toroid_field), [],
             "8829eadb4f10cef3e8df34860f6fd6ce8edb3f5f7365f751f7f0493109d3f97f")


@pytest.mark.slow
def test_h4b_new_solenoid_without_walls_s06():
    """Judged-only geometry G4. Judged: dB 2.1e-11, 87 iterations."""
    mesh, J = _g4(0.6)
    _compare(mesh, J, [], "d139149acb9b9cbe6d8b65197cb103613f5a4cb072ccc810f7b6bac701683faf")


@pytest.mark.slow
def test_h4c_new_solenoid_side_wall_s05():
    """Judged-only geometry G4 with a flux wall on the side. Judged: dB 8.3e-12, 92 iterations."""
    mesh, J = _g4(0.5)
    _compare(mesh, J, ["side"], "a2a2733dee2968a3249c8a6ecf3235a9e747a7fb2b69fe23acfffd4a32a31c95")


def _toroid_system():
    mesh = toroid_mesh(14)
    J = curl_current_density(mesh, toroid_field)
    d = solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS)
    return mesh, J, d


def test_injection_i_ii_kernel_part_is_rejected_then_projected():
    mesh, _, d = _toroid_system()
    free = d.gauge.free_edges
    K = d.stiffness[free][:, free].tocsr()
    rhs = d.load[free]
    A = K.copy()
    A.data = np.ldexp(A.data, -_spd_solve.exponent(float(K.diagonal().max())))
    b = np.ldexp(rhs, -_spd_solve.exponent(float(np.abs(rhs).max())))
    G = d.gauge.incidence.tocsr()
    project = curl_iterate.KernelProjection(G)
    apply, _ = curl_iterate.hx_preconditioner(A, curl_iterate.nodal_interpolation(d.space, free))
    x, converged, _ = curl_iterate.projected_pcg(A, b, curl_iterate.iteration_cap(A.shape[0]), apply, project, {})
    assert converged
    target = max(curl_iterate.kernel_measure(G, b), curl_iterate.PROJECTION_FLOOR)
    r = project(b - A @ x, {})
    Gy = G @ np.random.default_rng(0).standard_normal(G.shape[1])
    lo, hi = 0.0, 1.0
    while curl_iterate.kernel_measure(G, r + hi * Gy) < 10 * target:
        hi *= 2.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if curl_iterate.kernel_measure(G, r + mid * Gy) < 10 * target:
            lo = mid
        else:
            hi = mid
    v = r + hi * Gy
    injected = curl_iterate.kernel_measure(G, v)
    assert abs(injected / (10 * target) - 1) <= 0.05
    assert not injected <= target                                          # (i)
    assert curl_iterate.kernel_measure(G, project(v, {})) <= target          # (ii)


def test_injection_iii_no_projection_passes_falls_back(monkeypatch):
    """(iii) is the fallback path. The equality of the fallback B with the direct B was added after
    the results; it is not a registered criterion."""
    mesh, J, d = _toroid_system()
    monkeypatch.setattr(curl_iterate, "PROJECTION_PASSES", 0)
    h = solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS, solver="hx-pcg")
    assert h.solver_info["path"] == "direct-fallback"
    assert np.array_equal(h.magnetic_flux_density, d.magnetic_flux_density)
